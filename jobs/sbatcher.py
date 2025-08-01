import os

SIM_TYPE = "qutrit"
N = 10  
NOISE_RATES = [0.1, 0.5, 1.0, 2.0]

# ========= PATH SETUP =========
JOBS_DIR = os.path.dirname(os.path.abspath(__file__))  # Absolute path to jobs/
SRC_DIR = os.path.abspath(os.path.join(JOBS_DIR, "..", "src"))  # Absolute path to src/
DATA_DIR = JOBS_DIR  # Output data stays in jobs/

if SIM_TYPE == "qubit":
    script_name = "hadamard_qubit_new.py"
elif SIM_TYPE == "qutrit":
    script_name = "hadamard_qutrit_new.py"
else:
    raise ValueError("Invalid SIM_TYPE. Choose 'qubit' or 'qutrit'.")

command = f"python {os.path.join(SRC_DIR, script_name)} {N} " + " ".join(map(str, NOISE_RATES))
job_name = f"bp_{SIM_TYPE}_{N}"

def darwin_sbatch(job_name, command, run_dir, data_dir):
    sbatch_file = os.path.join(run_dir, f"{job_name}.sbatch")
    log_file = os.path.join(data_dir, f"{job_name}")

    with open(sbatch_file, "w") as f:
        f.write("#!/bin/bash -l\n")
        f.write(f"#SBATCH --job-name={job_name}\n")
        f.write("#SBATCH --nodes=1\n")
        f.write("#SBATCH --exclusive\n")
        f.write("#SBATCH --time=2-0:00:00\n")
        f.write("#SBATCH --no-requeue\n")
        f.write(f"#SBATCH --output={log_file}.out\n")
        f.write(f"#SBATCH --error={log_file}.err\n")
        f.write("#SBATCH --qos=long\n")
        f.write("conda activate qaravan\n")
        f.write(command + "\n")

    os.system(f"sbatch {sbatch_file}")

# Run the sbatch generation function
darwin_sbatch(job_name, command, JOBS_DIR, DATA_DIR)
print(f"Sbatch job {job_name} submitted.")