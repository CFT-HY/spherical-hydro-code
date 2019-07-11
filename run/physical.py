import numpy as np
import hydro_eos as hye

gstar=106.75
gdeg=gstar*np.pi*np.pi/90.
A=0.5*(2./9.)
l_w=2.
dgdeg=gdeg/2.
phi_b=2*np.sqrt(6*dgdeg)/np.sqrt((3-np.sqrt(1-4*A)-12*A)/((1-4*A)*l_w*l_w))
lamb=(1+np.sqrt(1-4*A))*(1+np.sqrt(1-4*A))/(2*phi_b*phi_b*l_w*l_w*(1+np.sqrt(1-4*A)-4*A))
alph=2*phi_b*lamb/(1+np.sqrt(1-4*A))
#lamb=0.5*l_w*l_w*(1+np.sqrt(1-4*A)-4*A)*alph*alph
gamm=A*alph*alph/lamb
bag=hye.Bag_model(gamm,alph,lamb,gdeg)

print(bag.__str__())
