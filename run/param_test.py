import numpy as np
import hydro_eos as hye


alpha0 = 0.167705098312
alpha = 0.04266243
gamma0 = 0.0427050983125
gamma = 0.0253906
lambd0 = 0.0731762745781
lambd = 0.0154321
gdeg = 34.25*np.pi**2/90.
#print(alpha**2-4*gamma*lambd)
#T = 0.25045964
T = 0.45
T0 = 0.70710678118654757
x = hye.bag_model(gamma, alpha, lambd, gdeg)
y = hye.high_T_model(gamma0, T0, alpha0, lambd0, gdeg)

print('field strength', x.strength_theta(T))
e = x.epsilon(x.phi_b(), T)
print('epsilon', e)
#print('B', e/100)
print('phi_b', x.phi_b())
#print(x.__str__())
phib = x.phi_b()
phi0 = 0.
deltaV = x.V_B(phi0) - x.V_B(phib)
print('delta V', deltaV)
print('sigma',x.sigma())
print('ell', x.ell(1))
print('A', 9/2*gamma*lambd/alpha**2)

#print('eikr transition strength', y.strength_theta(0.86))
#print('bag transiotion strength', x.strength_theta(T))
#print('bag t-init', T)

def T_N_bag(strength, bag_mod):
   C = bag_mod.strength_theta(1)
   return np.power(strength/C, -1/4.)
print('T_N', T_N_bag(0.05, x))
