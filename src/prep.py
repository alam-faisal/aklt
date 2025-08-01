import sys
import os
#sys.path.append(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from tensorQ import *
from tqdm.notebook import tqdm
import pickle


def convert_from_matlab(qc): 
    circ = scipy.io.loadmat(qc)['qc'] if type(qc) == str else qc
    sites = np.concatenate([circ[:,1][i][0] for i in range(circ.shape[0])])
    n = np.max(sites)
    local_dim = circ[0][0].shape[0]

    gate_list = []
    for (mat, indices, name) in circ: 
        if len(mat.shape) == 4: 
            indices = np.array(indices, dtype=int)
            ind = indices[0][::-1]-1
            g = CNOT3(ind, n) if local_dim == 3 else CNOT(ind, n)
        else: 
            if name[0] == 'rz':
                g = RZ01(indices[0]-1, mat.T) if local_dim == 3 else RZ(indices[0]-1, mat.T)
                #g = Gate("Single qutrit", indices[0]-1, mat.T) if local_dim == 3 else Gate("Single qubit",
                #                                                                indices[0]-1, mat.T)
            elif name == 'randc' and mat.shape[0] == 2: 
                #g = U(indices[0]-1, mat.T)
                g = Gate("Single qutrit", indices[0]-1, mat.T) if local_dim == 3 else Gate("Single qubit",
                                                                                indices[0]-1, mat.T)
            else: 
                g = Gate("Single qutrit", indices[0]-1, mat.T) if local_dim == 3 else Gate("Single qubit",
                                                                                indices[0]-1, mat.T)
        gate_list.append(g)
    return Circuit(gate_list)

dir = os.path.dirname(os.path.abspath(__file__))
gates_path = os.path.join(dir, "..", "bp_gates")
with open(os.path.join(gates_path, "aklt_qutrit_mat.pickle"), "rb") as f:
    aklt_mat = -1j*pickle.load(f) 

def pbc_aklt_circ(n, local_dim=3, perturb=0.0): 
    if local_dim == 3: 
        gate_list = [SX01(n), RZ01([n],np.diag([-1,1,1])), CNOT3([n+1,n], n+2)] + [Gate("A", [n-i-1, n-i], aklt_mat) 
                                                                                   for i in range(n)]
        gate_list.insert(4, RZ01([n-1], perturb*np.pi))
        return Circuit(gate_list)
    else: 
        raise NotImplementedError("not yet implemented")
    
def isometry_and_project(mpdo, full=True): 
    proj0 = np.array([1,0,0]) if mpdo.local_dim == 3 else np.array([1,0])
    proj1 = np.array([0,1,0]) if mpdo.local_dim == 3 else np.array([0,1])    
    iso = np.array([[1,0,0,0],[0,1,0,0],[0,0,1,0]]).T
    
    if mpdo.local_dim == 2: 
        sites = copy.deepcopy(mpdo.sites)
        new_sites = [sites[0]]
        for i in range(1,len(sites)-1,2): 
            l_dim = sites[i].shape[0]
            r_dim = sites[i+1].shape[1]
            s_dim = mpdo.local_dim * mpdo.local_dim
            new_site = ncon((sites[i], sites[i+1]), ([-1,1,-3,-5],[1,-2,-4,-6])).reshape(l_dim, r_dim, 
                                                                                         s_dim, s_dim)
            new_sites.append(new_site)
        new_sites.append(sites[-1])
        new_mpdo = MPDO(new_sites)
        new_mpdo = new_mpdo.apply_isometry(np.arange(1,new_mpdo.num_sites-1), iso)
        
    else: 
        new_mpdo = mpdo
    
    new_mpdo0 = copy.deepcopy(new_mpdo)
    new_mpdo0 = new_mpdo0.project(0, proj0)
    new_mpdo0 = new_mpdo0.project(new_mpdo.num_sites - 2, proj0)
    
    new_mpdo1 = copy.deepcopy(new_mpdo)
    new_mpdo1 = new_mpdo1.project(0, proj1)
    new_mpdo1 = new_mpdo1.project(new_mpdo.num_sites - 2, proj1)
    
    if full: 
        return new_mpdo0 + new_mpdo1
    
    else:
        dmat = (new_mpdo0 + new_mpdo1).to_matrix()
        state = np.linalg.eigh(dmat)[1][:,-1]
        state = state/np.linalg.norm(state)
        prob = np.abs(state)
        return prob, state

def fidelity_run(n, t1, t2, coupling=0.0):
    one_time = 40/1000 
    two_time = 500/1000
    
    src_dir = os.path.dirname(os.path.abspath(__file__))
    parent_dir = os.path.dirname(src_dir)
    circuits_folder = os.path.join(parent_dir, "prep_circuits")
    qubit_file = os.path.join(circuits_folder, f"qubit_qc_N{n}_theta0.mat")
    qutrit_file = os.path.join(circuits_folder, f"qutrit_qc_N{n}_theta0.mat")
    
    qubit_circ = convert_from_matlab(qubit_file)
    qubit_nm = QubitNoise(t1, t2, one_time, two_time, coupling=coupling)
    
    qutrit_circ = convert_from_matlab(qutrit_file)
    qutrit_nm = QutritNoise(t1, t2, one_time, two_time, coupling=coupling)
    
    qubit_mpdo = nt_sim(qubit_circ, msvr=1e-12)
    qubit_mpdo_noisy = nt_sim(qubit_circ, msvr=1e-12, nm=qubit_nm)
    qubit_fidelity = two_norm_fidelity(qubit_mpdo, qubit_mpdo_noisy)
    
    qutrit_mpdo = nt_sim(qutrit_circ, msvr=1e-12)
    qutrit_mpdo_noisy = nt_sim(qutrit_circ, msvr=1e-12, nm=qutrit_nm)
    qutrit_fidelity = two_norm_fidelity(qutrit_mpdo, qutrit_mpdo_noisy)
    
    print(f"Two norm fidelity of qubit preparation of {n} spin AKLT state with coupling {coupling} is: {qubit_fidelity}")
    print("")
    print(f"Two norm fidelity of qutrit preparation of {n} spin AKLT state with coupling {coupling} is: {qutrit_fidelity}")
    print("")
    
    return qubit_fidelity, qutrit_fidelity