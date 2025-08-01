from prep import *

with open(os.path.join(gates_path, "cH_qutrit.pickle"), "rb") as f:
    sols, _ = pickle.load(f)
    cH = sols[3]

ccx1 = convert_from_matlab(os.path.join(gates_path, "ccx.mat")) # when target is at 0
ctrl_circ = convert_from_matlab(os.path.join(gates_path, "cA.mat"))
ctrl_swap_circ = convert_from_matlab(os.path.join(gates_path, "cAswap_pulses.mat"))

swap_circ = Circuit([CNOT3([0,1], 2), CNOT3([1,0], 2), CNOT3([0,1], 2)], 2)
cad = ctrl_circ.dag()
cad_swap = ctrl_swap_circ.dag()

with open(os.path.join(gates_path, "cAX_qutrit_4.pickle"), "rb") as f:
    sols, data = pickle.load(f)
    cadx = sols[1].dag()

ccx2 = Circuit([RZ01(2, np.pi), X01(2)] + ccx1.gate_list + [X01(2)], 3) # when target is at 1

s_rz01 = RZ01(0, np.diag([-1,1,1]))
cnot = CNOT3([1,0], 4)
A = Gate('A', [0,1], aklt_mat)

gate_blocks = [ctrl_circ, ctrl_swap_circ, cad, cad_swap, cadx]
single_gates = [cH, ccx1, ccx2, swap_circ, s_rz01, cnot, A]

def had_circ(n, psi_out, phi_out, psi_p, phi_p, superops, im=False, compiled=True): 
    ctrl_superop, ctrl_swap_superop, cad_superop, cad_swap_superop, cadx_superop = superops
    nh = n+5
    
    a = phi_p*np.pi
    b = psi_p*np.pi
    phi_rz01 = RZ01(0, a)
    psi_rz01 = RZ01(0, b)
    crz01_a = Circuit([RZ01(1,a/2), CNOT3([0,1], 2), RZ01(0, -a/2), CNOT3([0,1], 2), RZ01(0, a/2)], 2)
    crz01_b = Circuit([RZ01(1,b/2), CNOT3([0,1], 2), RZ01(0, -b/2), CNOT3([0,1], 2), RZ01(0, b/2)], 2)
    
    gate_list = [H01(n+2)]
    
    if im: 
        gate_list.append(SDG01(n+2))
        
    if psi_out == 1:
        gate_list += [X01(0), X01(n+4)]
    
    if compiled: 
        gate_list += shift_gate_list(cH, n+1) + shift_gate_list(ccx1, n+1) + shift_gate_list(crz01_a, n+1)
        for i in range(n-1): 
            gate_list += [ctrl_swap_superop.shift(n-i)]
        gate_list += [ctrl_superop.shift(1)]
        gate_list += shift_gate_list(swap_circ, 0) + shift_gate_list(swap_circ, n+3)
            
    else:
        gate_list += [CUGate([n+1,n+2], SX01(0), nh), CUGate([n+1,n+2], s_rz01, nh)]
        gate_list += [CUGate([n+2,n+3,n+1], cnot, nh)] + [CUGate([n+1,n+2], phi_rz01, nh)]
        for i in range(n-1): 
            gate_list += [CUGate([n-i, n+1-i, n+2-i], A, nh), SWAP3([n+1-i,n+2-i])]    
        gate_list += [CUGate([1,2,3], A, nh)]
        gate_list += [SWAP3([0,1]), SWAP3([n+3,n+4])]
        
    if compiled and psi_out == 0: 
        gate_list += [cad_superop.shift(1)]
        for i in range(n-1): 
            #gate_list += shift_gate_list(cad_swap, 2+i) #[cad_swap_superop.shift(2+i)] 
            gate_list += [SWAP3([3+i,4+i]), cad_superop.shift(2+i)] 
    
    elif compiled and psi_out == 1: 
        gate_list += [cadx_superop.shift(1)]
        for i in range(n-1): 
            #gate_list += [SWAP3([3+i,4+i]), cadx_superop.shift(2+i)] 
            gate_list += [cad_swap_superop.shift(2+i)] 
    else: 
        gate_list += [CUGate([1,2,3], A.dag(), nh)] 
        for i in range(n-1): 
            gate_list += [SWAP3([3+i,4+i]), CUGate([2+i,3+i,4+i], A.dag(), nh)]
    
    if compiled: 
        gate_list += shift_gate_list(crz01_b.dag(), n+1) 
    else: 
        gate_list += [CUGate([n+1,n+2], psi_rz01.dag(), nh)] 
        
    if compiled and psi_out == 0: 
        #gate_list += shift_gate_list(ccx1.dag(), n+1)
        gate_list += [CUGate([n+2,n+3,n+1], cnot.dag(), nh)]
    
    elif compiled and psi_out == 1:
        gate_list += shift_gate_list(ccx2, n+1)
    else:
        gate_list += [CUGate([n+2,n+3,n+1], cnot.dag(), nh)]
    
    if compiled: 
        gate_list += shift_gate_list(cH.dag(), n+1)
    else:
        gate_list += [CUGate([n+1,n+2], s_rz01.dag(), nh), CUGate([n+1,n+2], SX01(0).dag(), nh)]
    
    if psi_out == 1 and phi_out == 0: 
        gate_list += [X01(n+2), CNOT3([n+3,n+2], nh)]
        gate_list += [SWAP3([n+1-i, n+2-i]) for i in range(n)]
        gate_list += [CNOT3([1,2], nh), X01(2), H01(2)]
        meas_qubits = [0,2,n+4]
        meas_outcomes = '000'
        
    elif psi_out == 0 and phi_out == 1: 
        gate_list += [X01(n+2), SWAP3([n+2,n+3]), CNOT3([n+4,n+3], nh)] 
        gate_list += [SWAP3([n+2-i, n+3-i]) for i in range(n+2)]
        gate_list += [CNOT3([0,1], nh), X01(1), H01(1)]
        meas_qubits = [0,1,n+4]
        meas_outcomes = '101'
        
    elif psi_out == 1 and phi_out == 1: 
        gate_list += [X01(n+2), CNOT3([n+3,n+2], nh), SWAP3([n+2,n+3]), CNOT3([n+4,n+3], nh)]
        gate_list += [SWAP3([n+2-i,n+3-i]) for i in range(n+1)]
        gate_list += [CNOT3([1,2], nh), SWAP3([1,2]), CNOT3([0,1], nh), X01(1), H01(1)]
        meas_qubits = [0,1,n+4]
        meas_outcomes = '101'
        
    else:
        gate_list.append(H01(n+2))
        meas_qubits = [0,n+2,n+4]
        meas_outcomes = '000'
        
    return Circuit(gate_list, nh), meas_qubits, meas_outcomes

def berry_phase(n, compiled=True, noise=False, noise_rate=1.0, coupling=1.0, quiet=True, msvr=1e-4):
    one_time = 40/1000 
    two_time = 500/1000
    t1 = 100/noise_rate
    t2 = 75/noise_rate

    qutrit_nm = QutritNoise(t1, t2, one_time, two_time, coupling=coupling) if noise else None
    
    ctrl_superop = circ_to_superop(ctrl_circ, 3, 0, nm=qutrit_nm)
    ctrl_swap_superop = circ_to_superop(ctrl_swap_circ, 3,0, nm=qutrit_nm)
    cad_superop = circ_to_superop(cad, 3, 0, nm=qutrit_nm)
    cad_swap_superop = circ_to_superop(cad_swap, 3, 0, nm=qutrit_nm)
    cadx_superop = circ_to_superop(cadx, 3, 0, nm=qutrit_nm)
    superops = [ctrl_superop, ctrl_swap_superop, cad_superop, cad_swap_superop, cadx_superop]
    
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
            circ, meas_qubits, meas_outcomes = had_circ(n, psi_out, phi_out, psi_p, phi_p, superops, im=False
                                                        , compiled=compiled)
            had_mpdo = nt_sim(circ, msvr=msvr, nm=qutrit_nm, quiet=quiet)
            re_prob = had_mpdo.outcome_prob(meas_qubits, meas_outcomes)

            circ, meas_qubits, meas_outcomes = had_circ(n, psi_out, phi_out, psi_p, phi_p, superops, im=True
                                                        , compiled=compiled)
            had_mpdo = nt_sim(circ, msvr=msvr, nm=qutrit_nm, quiet=quiet)
            im_prob = had_mpdo.outcome_prob(meas_qubits, meas_outcomes)
            
            re_ov = (4*re_prob - 1 - p_phi)/(2*np.sqrt(p_phi*p_psi))
            im_ov = (4*im_prob - 1 - p_phi)/(2*np.sqrt(p_phi*p_psi))
            overlap += re_ov + im_ov * 1.j
        
        print(np.angle(overlap))
        phase += np.angle(overlap)
        print(had_mpdo.get_max_dim())
    return phase

def main(n, noise_rates):
    jobs_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "jobs"))
    filename = os.path.join(jobs_dir, f"bp_qutrit_{n}.pickle")

    for noise_rate in noise_rates:
        phase = berry_phase(n, noise=True, noise_rate=noise_rate, coupling=0.0)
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

if __name__ == "__main__":
    import sys
    n = int(sys.argv[1])
    noise_rates = [float(x) for x in sys.argv[2:]]
    main(n, noise_rates)