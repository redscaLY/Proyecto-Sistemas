import numpy as np
import sympy as sp

eta, K, N, J, L, R, b, tau_m, theta_0, s = sp.symbols("eta K N J L R b tau_m theta_0 s")

L_1 = -eta*K**2*N**2/(J*L)*s**(-2)
L_2 = -R/L*s**(-1)
L_3 = -b/J*s**(-1)
L_4 = -tau_m*sp.cos(theta_0)/J*s**(-2)

P_1 = eta*N*K/(J*L)*s**(-3)

Delta = 1 - (L_1+L_2+L_3+L_4) + (L_2*L_3 + L_2*L_4)

T = sp.simplify(P_1*1/Delta)

T_num,T_den = T.as_numer_denom()

coef_lider = sp.LC(T_den, s)

T = (T_num/coef_lider)/sp.monic(T_den, s)

print(sp.latex(T))

# Código comentado devuelve respuesta simbólica, termina siendo ridícula
# Polos = sp.roots(T_den, s)  
# for polo in Polos:
#     print(sp.latex(sp.simplify(polo)))

valores = {eta : 0.85, # adim
           K : 0.025, # V s/rad
           N : 20, # adim
           J : 1/3*0.10*0.25**2 + 0.5*0.25**2 + 20**2*5e-6, # kg m^2
           L : 2e-3, # H
           R : 2, # ohm
           b : 2e-5, # 
           tau_m : (0.10/2 + 0.50)*9.81*0.25, # N m
           }

angulos = [0, 30, 60, 90, 120]

print(1/3*0.10*0.25**2 + 0.5*0.25**2 + 20**2*5e-6)

for theta in angulos:
    ec_car = T_den.subs(valores).subs(theta_0, np.deg2rad(theta))
    soluciones = sp.solve(ec_car, s)
    print(f"theta = {theta}")
    for i in range(3):
        print(rf"s_{i} = {soluciones[i]}")