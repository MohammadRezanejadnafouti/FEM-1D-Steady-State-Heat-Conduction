# -------------------------------------------------------------------- #
# Mohammad Rezanejadnafouti (mxr861@case.edu)                          #
# Dept. of Civil Engineering                                           #
# Case Western Reserve University                                      #
# -------------------------------------------------------------------- #

# -------------------------------------------------------------------- #
# Mesh refinement for 1D steady-state heat conduction using FEM        #
# Uniform meshes with 2, 4, 8 and 16 linear elements                  #
# Convergence of the natural boundary heat flux error                 #
# See Fish and Belytschko (2007), Problem 5.2                          #
# -------------------------------------------------------------------- #
import numpy as np
from matplotlib import pyplot as plt

# data
k = 5
s= 100
L = 20

# exact solution for T , dT/dx , q

def exact_T(x):
    return -10*x**2+400*x
def exact_dTdx(x):
    return -20*x + 400
def exact_q(x):
    return -k*exact_dTdx(x)

# FEM
def fem_solution(n_el):
    h = L/n_el
    # nodes
    nodes = np.linspace(0,L,n_el+1)

    # stiffness matrix for each element 
    ke = (k/h )*np.array([[1 , -1] , [-1 , 1]])

    # load vector
    fe = (h*s/2)*np.array([1,1])

    # Global stiffness matrix and load vector
    K = np.zeros((n_el+1,n_el+1))
    F = np.zeros(n_el+1)
    for i in range(n_el):
        # nodes of each element
        n1 , n2 = i , i+1
        # assamble stiffness 
        K[np.ix_([n1,n2] , [n1,n2])] += ke
        # assemble load
        F[[n1,n2]]+=fe

    # boundary condition
    T = np.zeros(n_el + 1)
    known = [0]
    unknown = []
    for i in range(n_el + 1):
        if i not in known:
            unknown.append(i)
        
    # reduced system
    K_reduced = K[np.ix_(unknown , unknown)]
    F_reduced = F[unknown] - K[np.ix_(unknown , known)] @ T[known]

    #solve system
    T[unknown]=np.linalg.solve(K_reduced , F_reduced)
    # fem solution dT/dx
    derivative_T_fem = np.diff(T)/h
    # heat flux
    q_h = -k * derivative_T_fem[-1] 
    return nodes , T , derivative_T_fem , q_h
# change mesh size
n_el_list = [2,4,8,16]
color = ['r' , 'b' , 'y' , 'g']

# plot exact solution
x = np.linspace(0,L,200)
T_exact = exact_T(x)
plt.figure()
plt.plot(x,T_exact,'k-',label = 'exact  solution')
# plot fem solution
for i , n in enumerate(n_el_list):
    nodes , T , derivative_T_fem , q_h = fem_solution(n)
    fem_T = np.interp(x,nodes,T)
    plt.plot(x, fem_T , '--' , color=color[i] , label=f'FEM solution with {n} elements')
plt.xlabel('x(m)')
plt.ylabel('T(°C)')
plt.title('Comparison exact and fem solution with different elements')
plt.legend()
plt.grid(True)
# error
error = []
h_values = []
plt.figure()
for n in (n_el_list):
    nodes , T , derivative_T_fem , q_h = fem_solution(n) 
    err = abs(q_h - exact_q(L))
    error.append(err)
    print(f'the computed heat flux with {n} elements is {q_h} and error  is {err:.4e}')
    h = L/n
    h_values.append(h)
    plt.plot(h_values , error , 'rs-')
plt.xlabel("Element length (m)")
plt.ylabel("error value")
plt.title("Convergence rate")
plt.grid(True)
plt.show()






