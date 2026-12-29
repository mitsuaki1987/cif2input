#!/bin/bash
#
# Run a command under NVIDIA MPS (Multi-Process Service) on Miyabi-G.
#
# The process with local rank 0 on each node starts the MPS daemon before the
# command and stops it when the command exits. The other processes on the node
# wait until the daemon is up, so that they do not create a CUDA context
# without MPS. Based on set_mps.sh in the Miyabi user's guide (5.7.1.3.2).
#
# Usage (inside a PBS job; CUDA_MPS_PIPE_DIRECTORY and CUDA_MPS_LOG_DIRECTORY
# are set by the system for each job):
#   unset OMPI_MCA_mca_base_env_list
#   mpirun -x PATH -x LD_LIBRARY_PATH -x OMP_NUM_THREADS -x CUDA_MPS_PIPE_DIRECTORY \
#          -x CUDA_MPS_LOG_DIRECTORY ~/bin/mps_wrapper.sh pw.x ...
#
# At most 48 MPS clients can run on one node (exclusive node use).
#
local_rank=${OMPI_COMM_WORLD_LOCAL_RANK:-0}

atexit () {
    trap - EXIT
    if [ "$local_rank" -eq 0 ]; then
        if pgrep -u "$USER" -f nvidia-cuda-mps-control > /dev/null; then
            echo quit | nvidia-cuda-mps-control
        fi
        [ -d "$CUDA_MPS_PIPE_DIRECTORY" ] && rm -rf "$CUDA_MPS_PIPE_DIRECTORY"
        [ -d "$CUDA_MPS_LOG_DIRECTORY" ] && rm -rf "$CUDA_MPS_LOG_DIRECTORY"
    fi
}

if [ "$local_rank" -eq 0 ]; then
    trap atexit EXIT HUP INT QUIT TERM USR1 USR2
    nvidia-cuda-mps-control -d
else
    # Wait (at most 30 s) for the daemon started by local rank 0
    for i in $(seq 300); do
        [ -e "$CUDA_MPS_PIPE_DIRECTORY/control" ] && break
        sleep 0.1
    done
fi

"$@"
status=$?
exit $status
