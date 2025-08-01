from prep import *

# import qubit gates from gates_path (defined in prep.py)
with open(os.path.join(gates_path, "cH_qubit.pickle"), "rb") as f:
    sols, _ = pickle.load(f)
    cH = sols[0]

with open(os.path.join(gates_path, "ccx1_qubit.pickle"), "rb") as f:
    sols, _ = pickle.load(f)
    ccx1 = sols[0]

with open(os.path.join(gates_path, "ccx2_qubit.pickle"), "rb") as f:
    sols, _ = pickle.load(f)
    ccx2 = sols[3]

with open(os.path.join(gates_path, "cA_qubit_10.pickle"), "rb") as f:
    sols, _ = pickle.load(f)
    ctrl_circ = sols[2]

ctrl_swap_circ = copy.deepcopy(ctrl_circ)
ctrl_swap_circ.gate_list += [CNOT([3,2], 4), CNOT([2,3], 4),CNOT([3,2], 4),CNOT([2,1], 4),CNOT([1,2], 4),
                                     CNOT([2,1], 4)]

swap_circ = Circuit([CNOT([1,0], 2), CNOT([0,1], 2), CNOT([1,0], 2)], 2)
cad = ctrl_circ.dag()
cad_swap = ctrl_swap_circ.dag()

with open(os.path.join(gates_path, "cAX_qubit_13.pickle"), "rb") as f:
    sols, data = pickle.load(f)
    cadx = sols[0].dag()

gate_blocks = [ctrl_circ, ctrl_swap_circ, cad, cad_swap, cadx]
single_gates = [cH, ccx1, ccx2, swap_circ]
    
def had_circ(n, psi_out, phi_out, psi_p, phi_p, im=False):
    nh = 2*n+5
    
    a = phi_p*np.pi
    b = psi_p*np.pi
    crz_a = Circuit([RZ(1,a/2), CNOT([0,1], 2), RZ(0, -a/2), CNOT([0,1], 2), RZ(0, a/2)], 2)
    crz_b = Circuit([RZ(1,b/2), CNOT([0,1], 2), RZ(0, -b/2), CNOT([0,1], 2), RZ(0, b/2)], 2)
    
    gate_list = [H(2*n+2)]
    
    if im: 
        gate_list.append(SDG(2*n+2))
    
    if psi_out == 1:
        gate_list += [X(0), X(2*n+4)]
    
    gate_list += shift_gate_list(cH, 2*n+1) + shift_gate_list(ccx1, 2*n+1) + shift_gate_list(crz_a, 2*n+1)
    for i in range(n-1): 
        gate_list += shift_gate_list(ctrl_circ, 2*(n-i)-1) + [SWAP([2*(n-i)+1, 2*(n-i)+2]), SWAP([2*(n-i), 2*(n-i)+1])]
        
    gate_list += shift_gate_list(ctrl_circ, 1) + shift_gate_list(swap_circ, 0) + shift_gate_list(swap_circ, 2*n+3)
    
    if psi_out == 0:
        gate_list += shift_gate_list(cad, 1)
    else: 
        gate_list += shift_gate_list(cadx, 1)
    
    for i in range(n-1):
        gate_list += [SWAP([4+2*i, 5+2*i]), SWAP([5+2*i, 6+2*i])] + shift_gate_list(cad, 3+2*i)

    gate_list += shift_gate_list(crz_b.dag(), 2*n+1) 
    if psi_out == 0: 
        gate_list += [CUGate([2*n+2, 2*n+3, 2*n+1], CNOT([1,0], nh), nh)]
    else:
        gate_list += shift_gate_list(ccx2, 2*n+1)
    
    gate_list += shift_gate_list(cH.dag(), 2*n+1)
                      
    if psi_out == 1 and phi_out == 0: 
        gate_list += [X(2*n+2), CNOT([2*n+3,2*n+2], nh)]
        gate_list += [SWAP([2*n+1-i, 2*n+2-i]) for i in range(2*n)]
        gate_list += [CNOT([1,2], nh), X(2), H(2)]
        meas_qubits = [0,2,2*n+4]
        meas_outcomes = '000'
    
    elif psi_out == 0 and phi_out == 1: 
        gate_list += [X(2*n+2), SWAP([2*n+2,2*n+3]), CNOT([2*n+4,2*n+3], nh)] 
        gate_list += [SWAP([2*n+2-i, 2*n+3-i]) for i in range(2*n+2)]
        gate_list += [CNOT([0,1], nh), X(1), H(1)]
        meas_qubits = [0,1,2*n+4]
        meas_outcomes = '101'
      
    elif psi_out == 1 and phi_out == 1: 
        gate_list += [X(2*n+2), CNOT([2*n+3,2*n+2], nh), SWAP([2*n+2,2*n+3]), CNOT([2*n+4,2*n+3], nh)]
        gate_list += [SWAP([2*n+2-i,2*n+3-i]) for i in range(2*n+1)]
        gate_list += [CNOT([1,2], nh), SWAP([1,2]), CNOT([0,1], nh), X(1), H(1)]
        meas_qubits = [0,1,2*n+4]
        meas_outcomes = '101'
        
    else:
        gate_list.append(H(2*n+2))
        meas_qubits = [0,2*n+2,2*n+4]
        meas_outcomes = '000'
        
    return Circuit(gate_list, nh), meas_qubits, meas_outcomes

def berry_phase(n, noise=False, noise_rate=1.0, coupling=1.0, quiet=True, msvr=1e-4): 

    one_time = 40/1000 
    two_time = 500/1000
    t1 = 100/noise_rate
    t2 = 75/noise_rate

    qubit_nm = QubitNoise(t1, t2, one_time, two_time, coupling=coupling) if noise else None
    perturb = [0.0, 0.5, 1.0, 1.5, 0.0]
    phase = 0.0
    for i in range(len(perturb)-1): 
        psi_p, phi_p = perturb[i], perturb[i+1]
        
        overlap = 0.0        
        for psi_out, phi_out in [[0,0], [0,1], [1,0], [1,1]]:
            
            # first we compute probabilities
            prep_circ = pbc_aklt_circ(n, perturb=phi_p)
            prep_mpdo = nt_sim(prep_circ)
            p_phi = prep_mpdo.outcome_prob([0,n+1], str(phi_out)*2)
            
            prep_circ = pbc_aklt_circ(n, perturb=psi_p)
            prep_mpdo = nt_sim(prep_circ)
            p_psi = prep_mpdo.outcome_prob([0,n+1], str(psi_out)*2)
            
            # next we run hadamard test for real and imaginary
            circ, meas_qubits, meas_outcomes = had_circ(n, psi_out, phi_out, psi_p, phi_p, 
                                                              im=False)
            had_mpdo = nt_sim(circ, msvr=msvr, nm=qubit_nm, quiet=quiet)
            re_prob = had_mpdo.outcome_prob(meas_qubits, meas_outcomes)
            
            circ, meas_qubits, meas_outcomes = had_circ(n, psi_out, phi_out, psi_p, phi_p, 
                                                              im=True)
            had_mpdo = nt_sim(circ, msvr=msvr, nm=qubit_nm, quiet=quiet)
            im_prob = had_mpdo.outcome_prob(meas_qubits, meas_outcomes)
            
            re_ov = (4*re_prob - 1 - p_phi)/(2*np.sqrt(p_phi*p_psi))
            im_ov = (4*im_prob - 1 - p_phi)/(2*np.sqrt(p_phi*p_psi))
            overlap += re_ov + im_ov * 1.j

        print(np.angle(overlap))
        phase += np.angle(overlap)
        print(had_mpdo.get_max_dim())
        
    return phase

def bp_run(n, noise_rates):
    jobs_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "jobs"))
    filename = os.path.join(jobs_dir, f"d_qubit_{n}.pickle")

    for noise_rate in noise_rates:
        phase = berry_phase(n, noise=True, noise_rate=noise_rate, coupling=1.0)
        print(f"Computed Berry phase for n={n}, noise_rate={noise_rate}: {phase}")

        if os.path.exists(filename):
            with open(filename, "rb") as f:
                nr, r = pickle.load(f)
        else: 
            nr, r = [], []
            
        nr.append(noise_rate)
        r.append(phase)

        with open(filename, "wb") as f:
            pickle.dump((nr, r), f)

    print(f"Results saved in {filename}")

def fidelity_run(n, noise_rates):
    jobs_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "jobs"))
    filename = os.path.join(jobs_dir, f"f_qubit_{n}.pickle")

    circ, _, _ = had_circ(n, 0, 0, 0.5, 0.0)
    exact_mpdo = nt_sim(circ, msvr=1e-4)

    for noise_rate in noise_rates: 
        t1 = 100/noise_rate
        t2 = 75/noise_rate
        one_time = 40/1000 
        two_time = 500/1000
        qubit_nm = QubitNoise(t1, t2, one_time, two_time, coupling=1.0)
        noisy_mpdo = nt_sim(circ, nm=qubit_nm, msvr=1e-4)
        fidelity = two_norm_fidelity(exact_mpdo, noisy_mpdo)
        print(fidelity)
    
        if os.path.exists(filename):
            with open(filename, "rb") as f:
                nr, f = pickle.load(f)
        else: 
            nr, f = [], []

        nr.append(noise_rate) 
        f.append(fidelity)
        with open(filename, "wb") as f:
            pickle.dump((nr, f), f)

    print(f"Results saved in {filename}")

if __name__ == "__main__":
    import sys
    run_type = sys.argv[1]
    n = int(sys.argv[2])
    noise_rates = [float(x) for x in sys.argv[3:]]
    if run_type == "bp_run": 
        bp_run(n, noise_rates)
    else: 
        fidelity_run(n, noise_rates)