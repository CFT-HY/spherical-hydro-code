import numpy as np
'''
Contains helper classes for high_T and bag models where once we set the potential 
parameters functions can be called for the potential, the derivatives of the
potential, internal energy, pressure, enthalpy and other parameters as functions
of phi and T.
'''

'''
High T expansion helper class.
'''
class high_T_model():

    # Initiate the class.
    def __init__(self,gamma,T_0,alpha,lambd,gdeg):
        self.gamma = float(gamma)
        self.T_0 = float(T_0)
        self.alpha = float(alpha)
        self.lambd = float(lambd)
        self.gdeg = float(gdeg)

    # If you print an high_T instance then this is called.
    def __str__(self):
        return (("high_T model\n"+"gamma = {:}\n T_0 = {:}\n alpha = {:}\n"
                    + "lambd = {:}\n gdeg = {:}\n").format(
                        self.gamma,self.T_0,self.alpha,self.lambd,self.gdeg))

    # Unormalised potential.
    def V_B(self,phi,T):
        return (0.5*self.gamma*(T*T-self.T_0*self.T_0)*phi*phi
                    - self.alpha*T*phi*phi*phi/3.
                    + 0.25*self.lambd*phi*phi*phi*phi)

    # Broken phase value of phi.
    def phi_b(self,T):
        a = self.lambd
        b = - self.alpha*T
        c = self.gamma*(T*T-self.T_0*self.T_0)
        return (-b + np.sqrt(b*b -4*a*c))/(2.*a)

    # Normalised potential.
    def V(self,phi,T):
        return self.V_B(phi,T) - self.V_B(self.phi_b(0),0)

    # Derivative of potential wrt phi.
    def dV_dphi(self,phi,T):
        return (self.gamma*(T*T-self.T_0*self.T_0)*phi - self.alpha*T*phi*phi
                    + self.lambd*phi*phi*phi) 

    # Second derivative of potential wrt phi.
    def d2V_dphi2(self,phi,T):
        return (self.gamma*(T*T-self.T_0*self.T_0) - 2.*self.alpha*T*phi
                    + 3.*self.lambd*phi*phi) 

    # Derivative of potential wrt T
    def dV_dT(self,phi,T):
        return self.gamma*T*phi*phi - self.alpha*phi*phi*phi/3.

    # Internal energy of system.
    def epsilon(self,phi,T):
        return 3.*self.gdeg*T*T*T*T + self.V(phi,T) - T*self.dV_dT(phi,T)

    # Pressure of system.
    def pressure(self,phi,T):
        return self.gdeg*T*T*T*T - self.V(phi,T)

    # Enthalphy of system (simply epsilon + pressure)
    def enthalpy(self,phi,T):
        return self.epsilon(phi,T) + self.pressure(phi,T)

    # Function showing how degrees of freedom change as a function of phi.
    def a(self,phi,T):
        return self.enthalpy(phi,T)/(4.*T*T*T*T)

    
    # Strength of transition at temperature T with given potential parameters.
    def strength_theta(self,T):
        return (self.epsilon(0,T) - self.epsilon(self.phi_b(T),T)
                    -3*(self.pressure(0,T) - self.pressure(self.phi_b(T),T))
                    )/(12*self.gdeg*T*T*T*T)

    # Thin wall approx to the wall thickness at temperature T.
    def ell(self,T):
        return 1/np.sqrt(self.d2V_dphi2(self.phi_b(T),T))

    # Mass squared in the symmetric phase.
    def m2(self,T):
        return self.gamma*(T*T-self.T_0*self.T_0)

    # Cubic term.
    def mu(self,T):
        return self.alpha*T

    # Surface tension in thin wall approximation.
    def sigma(self):
        return ((2*np.sqrt(2)*self.alpha*self.alpha*self.alpha)
                    *self.Tc()*self.Tc()*self.Tc()
                    /(81.*self.lambd*self.lambd*np.sqrt(self.lambd)))

    # Critical temperature.
    def Tc(self):
        return np.sqrt(self.T_0*self.T_0/
                           (1 - 2.*self.alpha*self.alpha
                                /(9*self.gamma*self.lambd)))
    
    # Change in effective degrees of freedom at temperature T.
    def da(self,T):
        return self.a(0,T) - self.a(self.phi_b(T),T)

'''
Bag model helper class. T_c always equals 1.
'''
class bag_model():

    # How to initiate a bag_model object.
    def __init__(self,gamma,alpha,lambd,gdeg):
        self.gamma = float(gamma)
        self.alpha = float(alpha)
        self.lambd = float(lambd)
        self.gdeg = float(gdeg)

    # If you print an bag instance then this is called.        
    def __str__(self):
        return (("bag model\n" + "gamma = {:}\n alpha = {:}\n" +
                     " lambd = {:}\n gdeg = {:}\n phi_b = {:}").format(
                         self.gamma,self.alpha,self.lambd,self.gdeg,self.phi_b()))

    # Unormalised temperature independent potential terms.
    def V_A(self,phi):
        return (0.5*self.gamma*phi*phi
                    - self.alpha*phi*phi*phi/3.
                    + 0.25*self.lambd*phi*phi*phi*phi)

    # Broken phase value of phi.
    def phi_b(self):
        a = self.lambd
        b = - self.alpha
        c = self.gamma
        return (-b + np.sqrt(b*b -4*a*c))/(2.*a)

    # Normalised temperature dependent potential
    def V_B(self,phi):
        return self.V_A(phi) - self.V_A(self.phi_b())

    # Function showing how degrees of freedom change as a function of phi.
    def a(self,phi):
        deltaV=self.V_B(0)-self.V_B(self.phi_b())
        return (self.gdeg - deltaV*phi*phi/(self.phi_b()*self.phi_b())
                    *(3 - 2*phi/self.phi_b()))

    # Derivative of a wrt phi.
    def da_dphi(self,phi):
        deltaV=self.V_B(0)-self.V_B(self.phi_b())
        return ( - deltaV*phi/(self.phi_b()*self.phi_b())
                    *(6. - 6.*phi/self.phi_b()))

    # Second derivative of a wrt phi.
    def d2a_dphi2(self,phi):
        deltaV=self.V_B(0)-self.V_B(self.phi_b())
        return ( - deltaV/(self.phi_b()*self.phi_b())
                     *(6. - 12.*phi/self.phi_b()))

    # Temperature dependent potential, normalised.
    def V(self,phi,T):
        return self.V_B(phi) - (self.a(phi) - self.gdeg)*T*T*T*T

    # Derivative of potential wrt phi.
    def dV_dphi(self,phi,T):
        return (self.gamma*phi - self.alpha*phi*phi +self.lambd*phi*phi*phi
                    - self.da_dphi(phi)*T*T*T*T)

    # Second derivative of potential wrt phi.
    def d2V_dphi2(self,phi,T):
        return (self.gamma - 2.*self.alpha*phi + 3.*self.lambd*phi*phi
                    - self.d2a_dphi2(phi)*T*T*T*T) 

    # Derivative of potential wrt temperature T.
    def dV_dT(self,phi,T):
        return -4*(self.a(phi) - self.gdeg)*T*T*T

    # Internal energy of system.
    def epsilon(self,phi,T):
        return 3.*self.a(phi)*T*T*T*T + self.V_B(phi)

    # Pressure of system.
    def pressure(self,phi,T):
        return self.a(phi)*T*T*T*T - self.V_B(phi)

    # Enthalphy of system (simply epsilon + pressure)
    def enthalpy(self,phi,T):
        return self.epsilon(phi,T) + self.pressure(phi,T)

    # Strength of transition at temperature T with given potential parameters.
    def strength_theta(self,T):
        return (self.epsilon(0,T) - self.epsilon(self.phi_b(),T)
                    -3*(self.pressure(0,T) - self.pressure(self.phi_b(),T))
                    )/(12*self.a(0)*T*T*T*T)

    # Thin wall approx to the wall thickness at temperature T.
    def ell(self,T):
        return 1/np.sqrt(self.d2V_dphi2(self.phi_b(),T))

    # Mass squared in the symmetric phase.
    def m2(self,T):
        deltaV=self.V_B(0)-self.V_B(self.phi_b())
        return self.gamma + 6.*deltaV/(self.phi_b()*self.phi_b())*T*T*T*T
                    
    # Cubic term.
    def mu(self,T):
        deltaV=self.V_B(0)-self.V_B(self.phi_b())
        return self.alpha + 6.*deltaV/(self.phi_b()*self.phi_b()
                                           *self.phi_b())*T*T*T*T

    # Surface tension in thin wall approximation.
    def sigma(self):
        return (np.power(self.alpha*(self.alpha
                                        + np.sqrt(self.alpha*self.alpha
                                                      - 4 *self.gamma*self.lambd))
                                        - 2*self.gamma*self.lambd,3/2.)
                    /(24.*self.lambd*self.lambd*np.sqrt(self.lambd)))

    # Change in effective degrees of freedom at temperature T.
    def da(self):
        return self.a(0) - self.a(self.phi_b())
