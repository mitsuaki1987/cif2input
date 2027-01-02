import math


def good_proc(nproc, ncore):
    if nproc > ncore:
        nproc = ncore
    else:
        for iproc in range(nproc):
            if ncore % nproc == 0:
                break
            else:
                nproc -= 1

    return nproc


def write_sh(nkcbz, nks, nkd, nk_path, atom, atomwfc_dict, host, npw_nbnd, rel):

    typ = sorted(set(atom))
    #
    nmem = npw_nbnd * nkcbz * 4.0**3 * 16.0 / 1.0e9 * 50.0  # Last is scale factor
    print("Estimated memory for WFC (GB) : ", nmem)
    pbs_ncpus = True  # Write ncpus in "#PBS -l select=..."
    if host == "wisteria":
        bindir = "~/program/qe/o/bin/"
        qsystem = "pj"
        mem_per_node = 32
        core_per_node = 48
        required_node = max(int(nmem / mem_per_node), 1)
        queue = "regular-o"
        if required_node > 2304:
            print("Too large system")
            exit(-1)
        maxnode = required_node
        jobscript_queue = "#PJM -L rscgrp=" + queue
        jobscript_node = "#PJM -L node="
        jobscript_mpi = "#PJM --mpi proc="
        jobscript_omp = "#PJM --omp thread="
        jobscript_time = "#PJM -L elapse="
        jobscript_workdir = "${PJM_O_WORKDIR}"
        mpiexec = "mpiexec"
    elif host == "ohtaka":
        bindir = "~/program/qe/bin/"
        qsystem = "slurm"
        mem_per_node = 256
        core_per_node = 128
        required_node = max(int(nmem / mem_per_node), 1)
        if required_node == 1:
            queue = "F1cpu"
            maxnode = 1
        elif required_node <= 4:
            queue = "F4cpu"
            maxnode = 4
        elif required_node <= 16:
            queue = "F16cpu"
            maxnode = 16
        elif required_node <= 36:
            queue = "F36cpu"
            maxnode = 36
        elif required_node <= 72:
            queue = "F72cpu"
            maxnode = 72
        elif required_node <= 144:
            queue = "F144cpu"
            maxnode = 144
        else:
            print("Too large system")
            exit(-1)
        jobscript_queue = "#SBATCH -p " + queue
        jobscript_node = "#SBATCH -N "
        jobscript_mpi = "#SBATCH -n "
        jobscript_omp = "#SBATCH -c "
        jobscript_time = "#SBATCH -t "
        jobscript_workdir = "${SLURM_SUBMIT_DIR}"
        mpiexec = "srun"
    elif host == "kugui":
        bindir = "~/program/qe/bin/"
        qsystem = "pbs"
        mem_per_node = 256
        core_per_node = 128
        required_node = max(int(nmem / mem_per_node), 1)
        if required_node <= 4:
            queue = "F1cpu"
            maxnode = 1
        elif required_node <= 4:
            queue = "F4cpu"
            maxnode = 4
        elif required_node <= 16:
            queue = "F16cpu"
            maxnode = 16
        else:
            print("Too large system")
            exit(-1)
        jobscript_queue = "#PBS -q " + queue
        jobscript_node = "#PBS -node "
        jobscript_mpi = "#PBS -mpi "
        jobscript_omp = "#PBS -omp "
        jobscript_time = "#PBS -l walltime="
        jobscript_workdir = "${PBS_O_WORKDIR}"
        mpiexec = "mpijob"
    elif host == "imr":
        bindir = "~/program/qe/bin/"
        qsystem = "pbs"
        mem_per_node = 256
        core_per_node = 128
        required_node = max(int(nmem / mem_per_node), 1)
        queue = "P_030"
        maxnode = 1
        jobscript_queue = "#PBS -q " + queue
        jobscript_node = "#PBS -node "
        jobscript_mpi = "#select=1:ncpus="
        jobscript_omp = "#PBS -omp "
        jobscript_time = "#PBS -l walltime="
        jobscript_workdir = "${PBS_O_WORKDIR}"
        mpiexec = "mpirun"
    elif host == "miyabi":
        #
        # Miyabi-G (NVIDIA GH200). MPS is always used so that several MPI
        # processes share one GPU. Up to 48 MPS clients per node are allowed,
        # but 16 processes is the sweet spot of speed vs. GPU memory
        # (about 1.6 GB per process).
        #
        bindir = "~/bin/mps_wrapper.sh ~/program/qe/bin/"  # MPS wrapper (installed copy of mps_wrapper.sh in this repository)
        pbs_ncpus = False
        qsystem = "pbs"
        mem_per_node = 96  # GPU memory (GB)
        core_per_node = 16
        required_node = max(int(nmem / mem_per_node), 1)
        queue = "regular-g"
        if required_node > 256:
            print("Too large system")
            exit(-1)
        maxnode = required_node
        jobscript_queue = "#PBS -q " + queue
        jobscript_node = ""
        jobscript_mpi = ""
        jobscript_omp = ""
        jobscript_time = "#PBS -l walltime="
        jobscript_workdir = "${PBS_O_WORKDIR}"
        mpiexec = "mpirun -x PATH -x LD_LIBRARY_PATH -x OMP_NUM_THREADS -x CUDA_MPS_PIPE_DIRECTORY -x CUDA_MPS_LOG_DIRECTORY"
    else:
        print("Unsupported host")
        exit(-1)
    print("Required node :", nmem / mem_per_node)
    #
    # binaries
    #
    pw = bindir + "pw.x"
    ph = bindir + "ph.x"
    proj = bindir + "projwfc.x"
    vf = bindir + "fermi_velocity.x"
    bands = bindir + "bands.x"
    sumpdos = bindir + "sumpdos.x"  # serial tool called without mpirun
    fproj = bindir + "fermi_proj.x"
    sctk = bindir + "sctk.x"
    #
    # Structure optimization
    #
    npool: int = min(core_per_node*maxnode, nks)
    nth = good_proc(int(core_per_node*maxnode / npool), core_per_node)
    ncore = npool*nth
    node = math.ceil(ncore / core_per_node)
    if host == "ohtaka" and node > 36:
        node = maxnode
    with open("rx.sh", 'w') as f:
        print("#!/bin/sh", file=f)
        print(jobscript_queue, file=f)
        if qsystem == "pbs":
            proc_per_node = int(core_per_node/nth)
            print("#PBS -l select=" + str(node) + (":ncpus=" + str(core_per_node) if pbs_ncpus else "")
                  + ":mpiprocs=" + str(proc_per_node) + ":ompthreads=" + str(nth), file=f)
            if host == "miyabi":
                print("#PBS -W group_list=gm21", file=f)
                print("#PBS -j oe", file=f)
        else:
            print(jobscript_node + str(node), file=f)
            print(jobscript_mpi + str(int(core_per_node*node/nth)), file=f)
            print(jobscript_omp + str(nth), file=f)
            if qsystem == "pj":
                print("#PJM -g gm21", file=f)
                print("#PJM -j", file=f)
                print("#PJM -x PJM_FEFS_CACHE_MODE=3", file=f)
        print(jobscript_time + "8:00:00", file=f)
        print("source ~/.bashrc", file=f)
        if host == "miyabi":
            print("unset OMPI_MCA_mca_base_env_list", file=f)
        print("cd", jobscript_workdir, file=f)
        if qsystem == "pj":
            print(mpiexec, "-of rx.out -n", npool, pw, "-nk", npool, "-in rx.in ", file=f)
        else:
            print(mpiexec, "-n", npool, pw, "-nk", npool, "-in rx.in > rx.out", file=f)
        print("find ./ -name \"pwscf.wfc*\" -delete", file=f)
        print("find ./ -name \"wfc*.dat\" -delete", file=f)
        print("find ./ -name \"*.upf\" -delete", file=f)
        print("find ./ -name \"*.UPF\" -delete", file=f)
    #
    # Charge optimization
    #
    with open("scf.sh", 'w') as f:
        print("#!/bin/sh", file=f)
        print(jobscript_queue, file=f)
        if qsystem == "pbs":
            proc_per_node = int(core_per_node / nth)
            print("#PBS -l select=" + str(node) + (":ncpus=" + str(core_per_node) if pbs_ncpus else "")
                  + ":mpiprocs=" + str(proc_per_node) + ":ompthreads=" + str(nth), file=f)
            if host == "miyabi":
                print("#PBS -W group_list=gm21", file=f)
                print("#PBS -j oe", file=f)
        else:
            print(jobscript_node + str(node), file=f)
            print(jobscript_mpi + str(int(core_per_node * node / nth)), file=f)
            print(jobscript_omp + str(nth), file=f)
            if qsystem == "pj":
                print("#PJM -g gm21", file=f)
                print("#PJM -j", file=f)
                print("#PJM -x PJM_FEFS_CACHE_MODE=3", file=f)
        print(jobscript_time + "8:00:00", file=f)
        print("source ~/.bashrc", file=f)
        if host == "miyabi":
            print("unset OMPI_MCA_mca_base_env_list", file=f)
        print("cd", jobscript_workdir, file=f)
        if qsystem == "pj":
            print(mpiexec, "-of scf.out -n", npool, pw, "-nk", npool, "-in scf.in", file=f)
        else:
            print(mpiexec, "-n", npool, pw, "-nk", npool, "-in scf.in > scf.out", file=f)
        print("find ./ -name \"pwscf.wfc*\" -delete", file=f)
        print("find ./ -name \"wfc*.dat\" -delete", file=f)
    #
    # Phonon
    #
    with open("ph.sh", 'w') as f:
        print("#!/bin/sh", file=f)
        print(jobscript_queue, file=f)
        if qsystem == "pbs":
            proc_per_node = int(core_per_node / nth)
            print("#PBS -l select=" + str(node) + (":ncpus=" + str(core_per_node) if pbs_ncpus else "")
                  + ":mpiprocs=" + str(proc_per_node) + ":ompthreads=" + str(nth), file=f)
            if host == "miyabi":
                print("#PBS -W group_list=gm21", file=f)
                print("#PBS -j oe", file=f)
        else:
            print(jobscript_node + str(node), file=f)
            print(jobscript_mpi + str(int(core_per_node*node/nth)), file=f)
            print(jobscript_omp + str(nth), file=f)
            if qsystem == "pj":
                print("#PJM -g gm21", file=f)
                print("#PJM -j", file=f)
                print("#PJM -x PJM_FEFS_CACHE_MODE=3", file=f)
        print(jobscript_time + "24:00:00", file=f)
        print("source ~/.bashrc", file=f)
        if host == "miyabi":
            print("unset OMPI_MCA_mca_base_env_list", file=f)
        print("cd", jobscript_workdir, file=f)
        if qsystem == "pj":
            print(mpiexec, "-of nscf_p.out -n", npool, pw, "-nk", npool, "-in nscf_p.in", file=f)
            print(mpiexec, "-of ph.out -n", npool, ph, "-nk", npool, "-in ph.in &&", file=f)
        else:
            print(mpiexec, "-n", npool, pw, "-nk", npool, "-in nscf_p.in > nscf_p.out", file=f)
            print(mpiexec, "-n", npool, ph, "-nk", npool, "-in ph.in > ph.out &&", file=f)
        print("find ./ -name \"pwscf.wfc*\" -delete &&", file=f)
        print("find ./ -name \"wfc*.dat\" -delete &&", file=f)
        print("find ./_ph0/ -name \"pwscf.dwf*\" -delete &&", file=f)
        print("find ./_ph0/ -name \"pwscf.bar*\" -delete &&", file=f)
        print("find ./_ph0/ -name \"pwscf.mix*\" -delete &&", file=f)
        print("find ./_ph0/ -name \"pwscf.recover*\" -delete &&", file=f)
        print("find ./_ph0/ -name \"pwscf.prd*\" -delete", file=f)
    #
    # Electron-phonon
    #
    with open("elph.sh", 'w') as f:
        print("#!/bin/sh", file=f)
        print(jobscript_queue, file=f)
        if qsystem == "pbs":
            proc_per_node = int(core_per_node / nth)
            print("#PBS -l select=" + str(node) + (":ncpus=" + str(core_per_node) if pbs_ncpus else "")
                  + ":mpiprocs=" + str(proc_per_node) + ":ompthreads=" + str(nth), file=f)
            if host == "miyabi":
                print("#PBS -W group_list=gm21", file=f)
                print("#PBS -j oe", file=f)
        else:
            print(jobscript_node + str(node), file=f)
            print(jobscript_mpi + str(int(core_per_node*node/nth)), file=f)
            print(jobscript_omp + str(nth), file=f)
            if qsystem == "pj":
                print("#PJM -g gm21", file=f)
                print("#PJM -j", file=f)
                print("#PJM -x PJM_FEFS_CACHE_MODE=3", file=f)
        print(jobscript_time + "8:00:00", file=f)
        print("source ~/.bashrc", file=f)
        if host == "miyabi":
            print("unset OMPI_MCA_mca_base_env_list", file=f)
        print("cd", jobscript_workdir, file=f)
        if qsystem == "pj":
            print(mpiexec, "-of nscf_pd.out -n", npool, pw, "-nk", npool, "-in nscf_pd.in", file=f)
            print(mpiexec, "-of elph.out -n", npool, ph, "-nk", npool, "-in elph.in &&", file=f)
        else:
            print(mpiexec, "-n", npool, pw, "-nk", npool, "-in nscf_pd.in > nscf_pd.out", file=f)
            print(mpiexec, "-n", npool, ph, "-nk", npool, "-in elph.in > elph.out &&", file=f)
        print("find ./ -name \"pwscf.wfc*\" -delete &&", file=f)
        print("find ./ -name \"wfc*.dat\" -delete &&", file=f)
        print("find ./_ph0/ -name \"pwscf.dwf*\" -delete &&", file=f)
        print("find ./_ph0/ -name \"pwscf.bar*\" -delete &&", file=f)
        print("find ./_ph0/ -name \"pwscf.mix*\" -delete &&", file=f)
        print("find ./_ph0/ -name \"pwscf.recover*\" -delete &&", file=f)
        print("find ./_ph0/ -name \"pwscf.prd*\" -delete", file=f)
    #
    # Electron-phonon matrix
    #
    with open("epmat.sh", 'w') as f:
        print("#!/bin/sh", file=f)
        print(jobscript_queue, file=f)
        if qsystem == "pbs":
            proc_per_node = int(core_per_node / nth)
            print("#PBS -l select=" + str(node) + (":ncpus=" + str(core_per_node) if pbs_ncpus else "")
                  + ":mpiprocs=" + str(proc_per_node) + ":ompthreads=" + str(nth), file=f)
            if host == "miyabi":
                print("#PBS -W group_list=gm21", file=f)
                print("#PBS -j oe", file=f)
        else:
            print(jobscript_node + str(node), file=f)
            print(jobscript_mpi + str(int(core_per_node*node/nth)), file=f)
            print(jobscript_omp + str(nth), file=f)
            if qsystem == "pj":
                print("#PJM -g gm21", file=f)
                print("#PJM -j", file=f)
                print("#PJM -x PJM_FEFS_CACHE_MODE=3", file=f)
        print(jobscript_time + "8:00:00", file=f)
        print("source ~/.bashrc", file=f)
        if host == "miyabi":
            print("unset OMPI_MCA_mca_base_env_list", file=f)
        print("cd", jobscript_workdir, file=f)
        print("bmax=`grep \"Highest band which contains FS\" vfermi.out elph.out| awk 'NR==1{print $NF}'`",
              file=f)
        print("bmin=`grep \"Lowest band which contains FS\" vfermi.out elph.out| awk 'NR==1{print $NF}'`",
              file=f)
        print("sed -i -e \"/elph_nbnd_min/c elph_nbnd_min=$bmin\" "
              "-e \"/elph_nbnd_max/c elph_nbnd_max=$bmax\" epmat.in", file=f)
        if qsystem == "pj":
            print(mpiexec, "-of nscf_pc.out -n", npool, pw, "-nk", npool, "-in nscf_pc.in", file=f)
            print(mpiexec, "-of epmat.out -n", npool, ph, "-nk", npool, "-in epmat.in &&", file=f)
        else:
            print(mpiexec, "-n", npool, pw, "-nk", npool, "-in nscf_pc.in > nscf_pc.out", file=f)
            print(mpiexec, "-n", npool, ph, "-nk", npool, "-in epmat.in > epmat.out &&", file=f)
        print("find ./ -name \"pwscf.wfc*\" -delete &&", file=f)
        print("find ./ -name \"wfc*.dat\" -delete &&", file=f)
        print("find ./_ph0/ -name \"pwscf.dwf*\" -delete &&", file=f)
        print("find ./_ph0/ -name \"pwscf.bar*\" -delete &&", file=f)
        print("find ./_ph0/ -name \"pwscf.mix*\" -delete &&", file=f)
        print("find ./_ph0/ -name \"pwscf.recover*\" -delete &&", file=f)
        print("find ./_ph0/ -name \"pwscf.prd*\" -delete", file=f)
    #
    # Projected DOS
    #
    npool = min(core_per_node*maxnode, nkd)
    nth = good_proc(int(core_per_node*maxnode / npool), core_per_node)
    ncore = npool * nth
    node = math.ceil(ncore / core_per_node)
    if host == "ohtaka" and node > 36:
        node = maxnode
    #
    # Atomwfc dictionary for fermi_proj.x
    #
    pfermi = {ityp: {il: [] for il in atomwfc_dict[ityp][:, 0]} for ityp in typ}
    ii = 0
    for iat in atom:
        for il in atomwfc_dict[iat]:
            for im in range(int(il[1])):
                ii += 1
                pfermi[iat][il[0]].append(ii)
                if rel:
                    ii += 1
                    pfermi[iat][il[0]].append(ii)
    #
    with open("proj.sh", 'w') as f:
        print("#!/bin/sh", file=f)
        print(jobscript_queue, file=f)
        if qsystem == "pbs":
            proc_per_node = int(core_per_node / nth)
            print("#PBS -l select=" + str(node) + (":ncpus=" + str(core_per_node) if pbs_ncpus else "")
                  + ":mpiprocs=" + str(proc_per_node) + ":ompthreads=" + str(nth), file=f)
            if host == "miyabi":
                print("#PBS -W group_list=gm21", file=f)
                print("#PBS -j oe", file=f)
        else:
            print(jobscript_node + str(node), file=f)
            print(jobscript_mpi + str(int(core_per_node*node/nth)), file=f)
            print(jobscript_omp + str(nth), file=f)
            if qsystem == "pj":
                print("#PJM -g gm21", file=f)
                print("#PJM -j", file=f)
                print("#PJM -x PJM_FEFS_CACHE_MODE=3", file=f)
        print(jobscript_time + "8:00:00", file=f)
        print("source ~/.bashrc", file=f)
        if host == "miyabi":
            print("unset OMPI_MCA_mca_base_env_list", file=f)
        print("cd ", jobscript_workdir, file=f)
        if qsystem == "pj":
            print(mpiexec, "-of nscf.out -n", npool, pw, "-nk", npool, "-in nscf.in", file=f)
            print(mpiexec, "-of vfermi.out -n 1", vf, "-in nscf.in", file=f)
        else:
            print(mpiexec, "-n", npool, pw, "-nk", npool, "-in nscf.in > nscf.out", file=f)
            print(mpiexec, "-n 1", vf, "-in nscf.in > vfermi.out", file=f)
        print("ef=`grep Fermi nscf.out| awk '{print $5}'`", file=f)
        print("emin=`echo \"${ef} - 10.0\" | bc -l`", file=f)
        print("emax=`echo \"${ef} + 10.0\" | bc -l`", file=f)
        print("sed -i -e '/emin/c emin = '${emin}'' -e '/emax/c emax = '${emax}'' proj.in", file=f)
        if qsystem == "pj":
            print(mpiexec, "-of proj.out -n", npool, proj, "-nk", npool, "-in proj.in", file=f)
        else:
            print(mpiexec, "-n", npool, proj, "-nk", npool, "-in proj.in > proj.out", file=f)
        #
        # Sum PDOS at each Atom and L
        #
        for ityp in typ:
            nwfc = 1
            for il in atomwfc_dict[ityp]:
                if rel and int(il[1]) > 1:
                    print("%s pwscf.pdos_atm*\\(%s\\)_wfc#%d* pwscf.pdos_atm*\\(%s\\)_wfc#%d* > pdos_%s%s"
                          % (sumpdos, ityp, nwfc, ityp, nwfc+1, ityp, il[0]), file=f)
                    nwfc += 2
                else:
                    print("%s pwscf.pdos_atm*\\(%s\\)_wfc#%d* > pdos_%s%s"
                          % (sumpdos, ityp, nwfc, ityp, il[0]), file=f)
                    nwfc += 1
        #
        # Fermi surface with atomic projection
        #
        for ityp in typ:
            for il in atomwfc_dict[ityp]:
                print("sed -e '$a %d\\n" % len(pfermi[ityp][il[0]]), end="", file=f)
                for ii in pfermi[ityp][il[0]]:
                    print(" %d" % ii, end="", file=f)
                print("' proj.in > proj_f.in", file=f)
                print(mpiexec, "-n 1", fproj, "-in proj_f.in", file=f)
                print("mv pwscf_proj.frmsf " + ityp + il[0] + ".frmsf", file=f)
        print("find ./ -name \"pwscf.wfc*\" -delete", file=f)
        print("find ./ -name \"wfc*.dat\" -delete", file=f)
    #
    # Band
    #
    npool = min(core_per_node*maxnode, nk_path)
    nth = good_proc(int(core_per_node*maxnode / npool), core_per_node)
    ncore = npool * nth
    node = math.ceil(ncore / core_per_node)
    if host == "ohtaka" and node > 36:
        node = maxnode
    with open("band.sh", 'w') as f:
        print("#!/bin/sh", file=f)
        print(jobscript_queue, file=f)
        if qsystem == "pbs":
            proc_per_node = int(core_per_node / nth)
            print("#PBS -l select=" + str(node) + (":ncpus=" + str(core_per_node) if pbs_ncpus else "")
                  + ":mpiprocs=" + str(proc_per_node) + ":ompthreads=" + str(nth), file=f)
            if host == "miyabi":
                print("#PBS -W group_list=gm21", file=f)
                print("#PBS -j oe", file=f)
        else:
            print(jobscript_node + str(node), file=f)
            print(jobscript_mpi + str(int(core_per_node*node/nth)), file=f)
            print(jobscript_omp + str(nth), file=f)
            if qsystem == "pj":
                print("#PJM -g gm21", file=f)
                print("#PJM -j", file=f)
                print("#PJM -x PJM_FEFS_CACHE_MODE=3", file=f)
        print(jobscript_time + "8:00:00", file=f)
        print("source ~/.bashrc", file=f)
        if host == "miyabi":
            print("unset OMPI_MCA_mca_base_env_list", file=f)
        print("cd ", jobscript_workdir, file=f)
        if qsystem == "pj":
            print(mpiexec, "-of band.out -n", npool, pw, "-nk", npool, "-in band.in", file=f)
            print(mpiexec, "-of bandsx.out -n", npool, bands, "-nk", npool, "-in bands.in", file=f)
            print(mpiexec, "-of pband.out -n", npool, proj, "-nk", npool, "-in proj.in", file=f)
        else:
            print(mpiexec, "-n", npool, pw, "-nk", npool, "-in band.in > band.out", file=f)
            print(mpiexec, "-n", npool, bands, "-nk", npool, "-in bands.in > bandsx.out", file=f)
            print(mpiexec, "-n", npool, proj, "-nk", npool, "-in proj.in > pband.out", file=f)
        #
        # Projected band
        #
        print("mv bands.projwfc_up bands.out.proj", file=f)
        for ityp in typ:
            for il in atomwfc_dict[ityp]:
                print("sed -e '2i", end="", file=f)
                for ii in pfermi[ityp][il[0]]:
                    print(" %d" % ii, end="", file=f)
                print("' -e '3c " + ityp + il[0] + ".xmgr' plotband.in > plotpband.in", file=f)
                if qsystem == "pj":
                    print(mpiexec, "-n 1 -stdin plotpband.in ~/bin/plotband.x", file=f)
                else:
                    print(mpiexec, "-n 1 ~/bin/plotband.x < plotpband.in", file=f)
    #
    # Twin k-grid calculation
    #
    npool: int = min(core_per_node*maxnode, nkcbz*2)
    nth = good_proc(int(core_per_node*maxnode / npool), core_per_node)
    ncore = npool*nth
    node = math.ceil(ncore / core_per_node)
    if host == "ohtaka" and node > 36:
        node = maxnode
    with open("twin.sh", 'w') as f:
        print("#!/bin/sh", file=f)
        print(jobscript_queue, file=f)
        if qsystem == "pbs":
            proc_per_node = int(core_per_node/nth)
            print("#PBS -l select=" + str(node) + (":ncpus=" + str(core_per_node) if pbs_ncpus else "")
                  + ":mpiprocs=" + str(proc_per_node) + ":ompthreads=" + str(nth), file=f)
            if host == "miyabi":
                print("#PBS -W group_list=gm21", file=f)
                print("#PBS -j oe", file=f)
        else:
            print(jobscript_node + str(node), file=f)
            print(jobscript_mpi + str(int(core_per_node*node/nth)), file=f)
            print(jobscript_omp + str(nth), file=f)
            if qsystem == "pj":
                print("#PJM -g gm21", file=f)
                print("#PJM -j", file=f)
                print("#PJM -x PJM_FEFS_CACHE_MODE=3", file=f)
        print(jobscript_time + "8:00:00", file=f)
        print("source ~/.bashrc", file=f)
        if host == "miyabi":
            print("unset OMPI_MCA_mca_base_env_list", file=f)
        print("cd", jobscript_workdir, file=f)
        if qsystem == "pj":
            print(mpiexec, "-of twin.out -n", npool, pw, "-nk", npool, "-in twin.in", file=f)
        else:
            print(mpiexec, "-n", npool, pw, "-nk", npool, "-in twin.in > twin.out", file=f)
    #
    # Coulomb matrix
    #
    node = maxnode
    nth = core_per_node
    npool = maxnode
    with open("kel.sh", 'w') as f:
        print("#!/bin/sh", file=f)
        print(jobscript_queue, file=f)
        if qsystem == "pbs":
            proc_per_node = int(core_per_node / nth)
            print("#PBS -l select=" + str(node) + (":ncpus=" + str(core_per_node) if pbs_ncpus else "")
                  + ":mpiprocs=" + str(proc_per_node) + ":ompthreads=" + str(nth), file=f)
            if host == "miyabi":
                print("#PBS -W group_list=gm21", file=f)
                print("#PBS -j oe", file=f)
        else:
            print(jobscript_node + str(node), file=f)
            print(jobscript_mpi + str(int(core_per_node*node/nth)), file=f)
            print(jobscript_omp + str(nth), file=f)
            if qsystem == "pj":
                print("#PJM -g gm21", file=f)
                print("#PJM -j", file=f)
                print("#PJM -x PJM_FEFS_CACHE_MODE=3", file=f)
        print(jobscript_time + "24:00:00", file=f)
        print("source ~/.bashrc", file=f)
        if host == "miyabi":
            print("unset OMPI_MCA_mca_base_env_list", file=f)
        if host == "wisteria":
            print("export XOS_MMM_L_ARENA_LOCK_TYPE=0", file=f)
        print("cd ", jobscript_workdir, file=f)
        if qsystem == "pj":
            print(mpiexec, "-of kel.out -n", npool, sctk, "-nk", npool, "-in sctk.in &&", file=f)
        else:
            print(mpiexec, "-n", npool, sctk, "-nk", npool, "-in sctk.in > kel.out &&", file=f)
        print("find ./ -name \"pwscf.wfc*\" -delete &&", file=f)
        print("find ./ -name \"wfc*.dat\" -delete", file=f)
    #
    # 0K calculation, lambda_mu_k, delta_f
    #
    node = maxnode
    with open("scdft0.sh", 'w') as f:
        print("#!/bin/sh", file=f)
        print(jobscript_queue, file=f)
        if qsystem == "pbs":
            print("#PBS -l select=" + str(node) + (":ncpus=" + str(core_per_node) if pbs_ncpus else "")
                  + ":mpiprocs=1:ompthreads=" + str(core_per_node), file=f)
            if host == "miyabi":
                print("#PBS -W group_list=gm21", file=f)
                print("#PBS -j oe", file=f)
        else:
            print(jobscript_node + str(node), file=f)
            print(jobscript_mpi + str(node), file=f)
            print(jobscript_omp + str(core_per_node), file=f)
            if qsystem == "pj":
                print("#PJM -g gm21", file=f)
                print("#PJM -j", file=f)
                print("#PJM -x PJM_FEFS_CACHE_MODE=3", file=f)
        print(jobscript_time + "3:00:00", file=f)
        print("source ~/.bashrc", file=f)
        if host == "miyabi":
            print("unset OMPI_MCA_mca_base_env_list", file=f)
        print("cd ", jobscript_workdir, file=f)
        print("sed -i -e \'/calculation/c calculation = \"lambda_mu_k\"\' sctk.in", file=f)
        if qsystem == "pj":
            print(mpiexec, "-of lambda_mu_k.out -n", node, sctk, "-nk", node, "-in sctk.in", file=f)
        else:
            print(mpiexec, "-n", node, sctk, "-nk", node, "-in sctk.in > lambda_mu_k.out", file=f)
        print("sed -i -e \'/calculation/c calculation = \"scdft\"\' sctk.in", file=f)
        if qsystem == "pj":
            print(mpiexec, "-of scdft0.out -n", node, sctk, "-nk", node, "-in sctk.in", file=f)
        else:
            print(mpiexec, "-n", node, sctk, "-nk", node, "-in sctk.in > scdft0.out", file=f)
        print("sed -i -e \'/calculation/c calculation = \"deltaf\"\' sctk.in", file=f)
        if qsystem == "pj":
            print(mpiexec, "-of deltaf.out -n", node, sctk, "-nk", node, "-in sctk.in", file=f)
        else:
            print(mpiexec, "-n", node, sctk, "-nk", node, "-in sctk.in > deltaf.out", file=f)
    #
    # Tc calculation
    #
    node = maxnode
    with open("scdft.sh", 'w') as f:
        print("#!/bin/sh", file=f)
        print(jobscript_queue, file=f)
        if qsystem == "pbs":
            print("#PBS -l select=" + str(node) + (":ncpus=" + str(core_per_node) if pbs_ncpus else "")
                  + ":mpiprocs=1:ompthreads=" + str(core_per_node), file=f)
            if host == "miyabi":
                print("#PBS -W group_list=gm21", file=f)
                print("#PBS -j oe", file=f)
        else:
            print(jobscript_node + str(node), file=f)
            print(jobscript_mpi + str(node), file=f)
            print(jobscript_omp + str(core_per_node), file=f)
            if qsystem == "pj":
                print("#PJM -g gm21", file=f)
                print("#PJM -j", file=f)
                print("#PJM -x PJM_FEFS_CACHE_MODE=3", file=f)
        print(jobscript_time + "3:00:00", file=f)
        print("source ~/.bashrc", file=f)
        if host == "miyabi":
            print("unset OMPI_MCA_mca_base_env_list", file=f)
        print("cd ", jobscript_workdir, file=f)
        print("sed -i -e \'/calculation/c calculation = \"scdft_tc\"\' sctk.in", file=f)
        if qsystem == "pj":
            print(mpiexec, "-of tc.out -n", node, sctk, "-nk", node, "-in sctk.in", file=f)
        else:
            print(mpiexec, "-n", node, sctk, "-nk", node, "-in sctk.in > tc.out", file=f)
