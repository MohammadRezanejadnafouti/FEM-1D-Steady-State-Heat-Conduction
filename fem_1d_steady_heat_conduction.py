# -------------------------------------------------------------------- #
# Mohammad Rezanejadnafouti (mxr861@case.edu)                          #
# Dept. of Civil Engineering                                           #
# Case Western Reserve University                                      #
# -------------------------------------------------------------------- #

# -------------------------------------------------------------------- #
# FEM for 1D steady-state heat conduction                              #
# with Dirichlet and Neumann boundary conditions                       #
# using two linear finite elements and a uniform heat source           #
# See Fish and Belytschko (2007), Problem 5.1, p. 123                    #
# -------------------------------------------------------------------- #
import numpy as np
from matplotlib import pyplot as plt

# data
k = 5
s= 100
n_el = 2
L = 20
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
    # assample stiffness 
    K[np.ix_([n1,n2] , [n1,n2])] += ke
    # assemle load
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

# comparison
exactsolution = -10*nodes**2 + 400*nodes
d_exactsolution = -20*nodes + 400
#plot
# exact solution T and dT/dx
x = np.linspace(0 , L , 200)
T_exact = -10*x**2 + 400*x
derivative_T_exact = -20*x + 400
# fem solution T
T_fem = np.interp(x , nodes , T)

# fem solution dT/dx
derivative_T_fem = np.diff(T)/h
print('this',derivative_T_fem)
x_steps = np.repeat(nodes , 2)[1:-1]
dT_dx_steps = np.repeat(derivative_T_fem , 2)

# results
print('Temperature at FEM nodes:' , T) 
print('Exact solution at nodes:' , exactsolution)
print('dT/dx per element by FEM :' , derivative_T_fem)
print('dT/dx per element by exact solution:' , d_exactsolution)
print("Heat flux per element q=-k dT/dx:", -k * derivative_T_fem )

#plot Temperature field
plt.figure()
plt.plot(x , T_exact , label = "Exact T(x)" )
plt.plot(x , T_fem , '--' , label = "FEM T(x)")
plt.plot(nodes , T , 'bs' , label="FEM nodes")
plt.xlabel("x (m)")
plt.ylabel("Temperature (°C)")
plt.title("Temperature field")
# plt.grid(True)
plt.legend()

#plot Temperature gradient
plt.figure()
plt.plot(x , derivative_T_exact , label = "Exact dT/dx" )
plt.plot(x_steps , dT_dx_steps , '--' , label = "FEM dT/dx")
plt.xlabel ("x(m)") 
plt.ylabel("dT/dx(°C/m)")
plt.title("Temperature gradient")
# plt.grid(True)
plt.legend()
plt.show()

