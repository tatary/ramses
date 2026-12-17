#!/usr/bin/ruby

=begin
Hybrid MPI + OpenMP submit script (Slurm, Intel oneAPI).
Derived from run_partial_intel.rb: the node allocation is the same
(NumThreadsPerProc cores per MPI task, 112 cores per node), but the extra
cores are now used by OpenMP threads instead of being left idle.
The binary must be built with OPENMP=1 (bin/Makefile.xd_intel).

No-dependency version: NumberofQueue jobs are submitted independently (no -d afterany).
Every job decides at run time which namelist to use: xd_rt_rs.nml if output_restart/
exists, otherwise xd_rt.nml (first start). A job exits at once if squeue shows another
RUNNING job of this user with the same working directory that started earlier (whatever
script submitted it), so two jobs never write to the same outputs. If squeue gives no
usable answer the job exits without running. (Until 2026-12-17 this was a lock directory
run.lock/, which did not see jobs of run_hybrid_intel.rb; a leftover run.lock/ is unused.)

ForceFirstNml = "Yes": the job that runs first reads xd_rt.nml even if output_restart/
exists (e.g. a restart from a numbered output, nrestart=N, in a directory that still has
an old output_restart/). Submitting creates the marker file force_first_nml; the first
job that goes on to run removes it and uses xd_rt.nml, all later jobs choose as above.
ForceFirstNml = "No": every job chooses by the presence of output_restart/.
=end

#Select your system.
System = "xd"

ForceFirstNml = "No"                              # "Yes": the first job to run reads xd_rt.nml regardless of output_restart/
#ForceFirstNml = "Yes"
NumberofQueue=10                                  # independent jobs (no dependency)
BinaryName1 = "./ramses/bin/ramses3d"
BinaryName2 = "./ramses/bin/ramses3d"
NumNodes=32
CoresPerNode=112
CoresPerSocket=56
ThreadsPerCore=2                                 # hardware threads per core: Slurm counts --cpus-per-task in these
                                                 # (339635: --cpus-per-task=4 gave 2 cores + their HT siblings per task)
CoresPerTask=7                                   # physical cores reserved per MPI task (7: 2 tasks per 14-core NUMA node, 16 tasks/node = 512 ranks on 32 nodes; 4: 28 tasks/node)
NumThreadsPerProc=7                              # OpenMP threads per MPI task (<= CoresPerTask; 1 = flat run with the same placement)
UseNoMultithread = true                          # true: --hint=nomultithread, Slurm then counts cores and leaves
                                                 #       the HT siblings unused (cpus-per-task = CoresPerTask)
                                                 # false: cpus-per-task = CoresPerTask*ThreadsPerCore (whole cores incl. HT)
CpusPerTask = UseNoMultithread ? CoresPerTask : CoresPerTask * ThreadsPerCore
NumProc = NumNodes * CoresPerNode / CoresPerTask
NumTasksPerNode = CoresPerNode / CoresPerTask
NumTasksPerSocket = CoresPerSocket / CoresPerTask
OmpStackSize = "128m"                            # godfine1+unsplit need ~8 MB per thread
KmpBlockTime = "1"                               # ms a worker spins after a parallel region (Intel default 200):
                                                 # 0 lets idle workers sleep so the serial parts (poisson...) run at
                                                 # single-core turbo; "200" restores the default (TODO.md 2d-3)

RunName = "rt_redo"
StartUp = "srun"
QName="M-large-a"
#QName="M-test-a"
#QName="P-test-a"
#QName="P-large-a"
PinDebug = false                                 # I_MPI_DEBUG=4 (pin table from rank 0) and --cpu-bind=verbose (one line per task)

def write_script(str, snapnum, new)

    outputfile = open(str,"w")
    outputfile.print "#!/bin/bash\n"
    outputfile.print '#SBATCH --job-name=', RunName, "\n"
    outputfile.print '#SBATCH --partition=', QName, "\n"
    outputfile.print '#SBATCH --nodes=', NumNodes.to_s, "\n"
    outputfile.print '#SBATCH --ntasks=', NumProc.to_s, "\n"
    outputfile.print '#SBATCH --ntasks-per-node=', NumTasksPerNode.to_s, "\n"
    outputfile.print '#SBATCH --ntasks-per-socket=', NumTasksPerSocket.to_s, "\n"
    outputfile.print '#SBATCH --cpus-per-task=', CpusPerTask.to_s, "\n"
    if UseNoMultithread
        outputfile.print "#SBATCH --hint=nomultithread\n"
    end
    outputfile.print "#SBATCH -o flat-%J.out\n"
    outputfile.print "#SBATCH --open-mode=append\n"    # a requeued job must not truncate its own log
    #outputfile.print "#SBATCH --mem=461G\n"    # memory per node
    outputfile.print "#SBATCH --mem=115G\n"    # memory per node
    outputfile.print "#SBATCH --time=24:00:00\n"
    #outputfile.print "#SBATCH --time=00:30:00\n"
    outputfile.print "#SBATCH --mail-type=BEGIN,END\n"
    outputfile.print "#SBATCH --mail-user=t.t.okamoto@gmail.com\n"
    outputfile.print ". /work/opt/local/bin/enable-oneapi.sh \n"
    outputfile.print "module swap PrgEnv-oneapi/2024.2 PrgEnv-oneapi/2025.3 \n"
    outputfile.print "export SLURM_MPI_TYPE=pmi2 \n"
    outputfile.print "export LD_LIBRARY_PATH=/lib64:${LD_LIBRARY_PATH} \n"
    #outputfile.print "export FI_OFI_RXM_USE_SRX=0 \n"
    #outputfile.print "export FI_VERBS_PREFER_XRC=0 \n"
    outputfile.print "\n"
    outputfile.print "# --- hybrid MPI + OpenMP ---\n"
    # --cpus-per-task in the header is not inherited by srun on Slurm >= 22.05
    outputfile.print "export SRUN_CPUS_PER_TASK=", CpusPerTask.to_s, "\n"
    outputfile.print "export OMP_NUM_THREADS=", NumThreadsPerProc.to_s, "\n"
    outputfile.print "export MKL_NUM_THREADS=1\n"
    # worker-thread stacks: the OpenMP work arrays live on the stack (ulimit -s only
    # covers the main thread; with 'unlimited' glibc even falls back to 2 MB threads)
    outputfile.print "export OMP_STACKSIZE=", OmpStackSize, "\n"
    # keep each thread on its own core inside the task's cpu set (a place is a core
    # with both hardware threads, so NumThreadsPerProc <= CoresPerTask means no HT sharing)
    outputfile.print "export OMP_PLACES=cores\n"
    outputfile.print "export OMP_PROC_BIND=close\n"
    outputfile.print "export KMP_BLOCKTIME=", KmpBlockTime, "\n"
    # let Slurm pin each task to its CoresPerTask cores (--cpu-bind=cores below);
    # Intel MPI then stays inside that cpu set, so I_MPI_PIN_DOMAIN is not needed
    if PinDebug
        outputfile.print "export I_MPI_DEBUG=4\n"
    end
    outputfile.print "\n"
    outputfile.print "ulimit -s unlimited\n"
    outputfile.print "ulimit -c 0\n"
    outputfile.print "\n"
    outputfile.print "cd ${SLURM_SUBMIT_DIR}\n"
    cpubind = PinDebug ? "verbose,cores" : "cores"
    # --hint is repeated on srun: like --cpus-per-task it is not reliably inherited from the header
    hint = UseNoMultithread ? " --hint=nomultithread" : ""
    srun = StartUp + " --cpus-per-task=" + CpusPerTask.to_s + hint + " --cpu-bind=" + cpubind
    # one running job per directory (2026-12-17). Ask Slurm which RUNNING jobs of this user have this working directory,
    # whatever script submitted them; yield to any that started earlier (same second: smaller job id), so of several
    # jobs starting together exactly one goes on. If squeue cannot answer, do not run.
    outputfile.print <<~'EOS'
      q=""; mystart=""
      for try in 1 2 3 4 5; do
        q=$(squeue -h -u "$USER" -t RUNNING -o "%i|%S|%Z" 2>/dev/null)
        mystart=$(echo "$q" | grep "^${SLURM_JOB_ID}|" | head -1 | cut -d"|" -f2)
        mywd=$(echo "$q" | grep "^${SLURM_JOB_ID}|" | head -1 | cut -d"|" -f3)
        if [ -n "$mystart" ] && [ -n "$mywd" ]; then break; fi
        mystart=""; sleep 20
      done
      mydir=$(readlink -f "$PWD")
      if [ -z "$mystart" ] || [ "$(readlink -f "$mywd")" != "$mydir" ]; then
        echo "squeue gave no usable answer: cannot tell whether another job runs in this directory: exit"; exit 1
      fi
      while IFS="|" read -r id st wd; do
        if [ -z "$id" ] || [ "$id" = "$SLURM_JOB_ID" ]; then continue; fi
        if [ "$(readlink -f "$wd")" != "$mydir" ]; then continue; fi
        if [[ "$st" < "$mystart" ]] || { [ "$st" = "$mystart" ] && [[ "$id" < "$SLURM_JOB_ID" ]]; }; then
          echo "job $id (started $st) is running in this directory: exit"; exit 0
        fi
      done <<< "$q"
    EOS
    # force_first_nml (written at submit time when ForceFirstNml = "Yes"): the first job to run takes xd_rt.nml
    outputfile.print 'if [ -e force_first_nml ]; then', "\n"
    outputfile.print '  rm -f force_first_nml; nml=xd_rt.nml; echo "force_first_nml found: forced to xd_rt.nml"', "\n"
    outputfile.print 'elif [ -d output_restart ]; then nml=xd_rt_rs.nml; else nml=xd_rt.nml; fi', "\n"
    outputfile.print 'echo "namelist: $nml"', "\n"
    outputfile.print srun, " ", BinaryName1, ' $nml', "\n"

    outputfile.flush
    outputfile.close
end

if ForceFirstNml == "Yes"
  `touch force_first_nml`
  print "ForceFirstNml: the first job to run will read xd_rt.nml\n"
elsif ForceFirstNml == "No"
  if File.exist?("force_first_nml")
    print "Warning: an old force_first_nml exists in this directory; remove it unless the first job should read xd_rt.nml\n"
  end
else
  print "ForceFirstNml must be \"Yes\" or \"No\"\n"
  exit(1)
end

(NumberofQueue).times{ |i|
  write_script("tmp_", i, 2)
  `chmod 744 ./tmp_`
  result = `sbatch ./tmp_`
  print "Submit ", i+1, "-th script:", result.chomp, "\n"
  `rm -rf ./tmp_`
}
