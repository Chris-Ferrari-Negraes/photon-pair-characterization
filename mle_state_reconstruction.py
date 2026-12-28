"""
Filename: mle_state_reconstruction
Author: Christopher Ferrari Negraes
Created: 2026-08-05
Modified: 2026-08-20
Description: Uses maximum likelihood estimation to generate from quantum state tomography (projective measurement) data the 
most likely "physically legal" density matrix for a 2-qubit polarization state.
"""
import numpy as np
from scipy import optimize
import matplotlib.pyplot as plt
from qutip import Qobj
from qutip.visualization import matrix_histogram

# Import the projective measurement data
data = np.genfromtxt("C:/Users/LabPC3cadpass/Documents/Christopher/Entangled Pair Source/State Tomography/Tomography Data/Projection Data/projection_data2026-08-21_16-55-40")

# Define the Jones vectors
H = np.array([1,0])
V = np.array([0,1])
D = (np.array([1,1]))*(1/(np.sqrt(2)))
R = (np.array([1,complex(0,1)]))*(1/(np.sqrt(2)))
L = (np.array([1,complex(0,-1)]))*(1/(np.sqrt(2)))

# Define the 2-qubit polarization state vectors for each projection
p1 = (np.outer(H,H)).flatten(order='C')
p2 = (np.outer(H,V)).flatten(order='C')
p3 = (np.outer(V,V)).flatten(order='C')
p4 = (np.outer(V,H)).flatten(order='C')
p5 = (np.outer(R,H)).flatten(order='C')
p6 = (np.outer(R,V)).flatten(order='C')
p7 = (np.outer(D,V)).flatten(order='C')
p8 = (np.outer(D,H)).flatten(order='C')
p9 = (np.outer(D,R)).flatten(order='C')
p10 = (np.outer(D,D)).flatten(order='C')
p11 = (np.outer(R,D)).flatten(order='C')
p12 = (np.outer(H,D)).flatten(order='C')
p13 = (np.outer(V,D)).flatten(order='C')
p14 = (np.outer(V,L)).flatten(order='C')
p15 = (np.outer(H,L)).flatten(order='C')
p16 = (np.outer(R,L)).flatten(order='C')
proj_states = np.array([p1,p2,p3,p4,p5,p6,p7,p8,p9,p10,p11,p12,p13,p14,p15,p16])

def rho(t):
    """
    Defines a parameterized density matrix of the form ρ=T†T/Tr{T†T}, where T is a lower triangular complex matrix with real diagonal entries. This ensures Hermiticity, non-negative definiteness, and unit trace.
    Args:
        t: A 1D array of 16 unknown parameters.
    Returns:
        pararho: A 4x4 matrix (2D array) of the above-mentioned form.
    """
    paramat = np.matrix([
                         [t[0],0,0,0],
                         [complex(t[4],t[5]),t[1],0,0],
                         [complex(t[10],t[11]),complex(t[6],t[7]),t[2],0],
                         [complex(t[14],t[15]),complex(t[12],t[13]),complex(t[8],t[9]),t[3]]
                         ])
    paramat_dag = paramat.conj().T
    pararho = np.matmul(paramat_dag,paramat)/(np.trace(np.matmul(paramat_dag,paramat)))
    return pararho

norm_factor = np.sum(data[:4]) # The normalization factor (expected coincidence count measurement in the absence of polarization optics)

def likelihood(x,counts):
    """
    Defines the likelihood function for a given density matrix yielding the observed coincidence count data, 
    assuming Gaussian counting statistics.
    Args:
        x: A 1D array of 16 unknown parameters.
        counts: A 1D array of coincidence count data (i.e. the projective measurement data).
    Returns:
        L: The likelihood function L(x).
    """
    rho_t = rho(x)
    L_terms = np.zeros(16)
    for v in range(16):
        nbar = np.real((norm_factor*(np.inner(np.conjugate(proj_states[v]),(np.matvec(rho_t,proj_states[v])))))[0,0]) # The expected number of coincidence counts under the vth projection
        L_terms[v] += ((nbar - counts[v])**2)/(2*nbar)
    L = np.sum(L_terms)
    return L

# Minimize the likelihood function
initial_guess = np.zeros(16) + 1 # An initial guess for the minimization algorithm (uniform parameter value array)
initial_guess2 = np.random.randn(16) # An alternative initial guess (random parameter values)
optimization_result = optimize.minimize(likelihood,x0=initial_guess2,args=data)
print(optimization_result)
optimal_parameters = optimization_result.x

optimal_rho = rho(optimal_parameters) # The optimal density matrix for describing the observed data

print("--------------")
print("Reconstructed Density Matrix:")
#print(optimal_rho)
print(np.round(optimal_rho,3))
print()

# Calculate other relevant metrics
### Purity
rho_square = np.matmul(optimal_rho,optimal_rho)
purity = np.real(np.trace(rho_square))
print(f"Purity: {purity:.3f}")
### Fidelity (to singlet state)
singlet = (np.matrix([[0,0,0,0],
                     [0,1,-1,0],
                     [0,-1,1,0],
                     [0,0,0,0]]))/2

#fidelity = np.real((np.trace(np.sqrt((np.matmul(np.sqrt(singlet),(np.matmul(optimal_rho,np.sqrt(singlet))))))))**2)

#print(f"Singlet state fidelity: {fidelity:.3f}")

# Visualize the reconstructed state
dmat = Qobj(optimal_rho)
plot1, real_part = matrix_histogram(dmat,x_basis=["VV","HV","VH","HH"],y_basis=["VV","HV","VH","HH"],bar_style="real",color_style="real")
plot2, img_part = matrix_histogram(dmat,x_basis=["VV","HV","VH","HH"],y_basis=["VV","HV","VH","HH"],bar_style="img",color_style="img")
plt.show()