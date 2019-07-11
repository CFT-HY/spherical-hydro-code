'''
Script for finding droplet profiles in the thermal case using hydro_eos for potentials.
'''
import scipy.integrate as sc
import matplotlib
#matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import decimal as dc
import hydro_eos as hye


#Set Precision
dc.getcontext().prec=25
# Print lots during shooting loop?
verbose = True

# Function for finding TN in bag given transition strength 
def T_N_bag(strength,bag_mod):
    C=bag_mod.strength_theta(1)
    return np.power(strength/C,-1/4.)

# Set to false to use high temperature approximation.
use_bag = True

# Bag model parameters
if use_bag == True:
    gstar = 106.75
    gdeg = gstar*np.pi*np.pi/90.
    A = 0.5*(2./9.)
    l_w = 2.          # thin wall ansatz
    dgdeg = gdeg*0.5  # gdeg*dabya
    phi_b = 2*np.sqrt(6*dgdeg)/np.sqrt((3-np.sqrt(1-4*A)-12*A)/(
        (1-4*A)*l_w*l_w))
    lamb=(1+np.sqrt(1-4*A))*(1+np.sqrt(1-4*A))/(2*phi_b*phi_b*
                                                l_w*l_w*(1+np.sqrt(1-4*A)-4*A))
    alph = 2*phi_b*lamb/(1+np.sqrt(1-4*A))
    gamm = A*alph*alph/lamb
    '''
    gamm = 0.0427  # Cutting 2019
    lamb = 0.0732  # dabya = 0.0059
    alph = 0.168
    '''
    bag = hye.bag_model(gamm, alph, lamb, gdeg)
    print('Bag', bag.__str__())
    print('Dabya', bag.da()/bag.a(0))

    # Decimal phib
    phi_b_decimal = (dc.Decimal(bag.phi_b()))
    phi_b = bag.phi_b()
    strength = 0.5
    TN = T_N_bag(strength,bag)
    print('T_N', TN)

    idstring='bag_str_{:}'.format(strength)


else:
    gammaHT= 0.4444 #0.055555556
    alphaHT= 0.1990 #0.043925
    lambdaHT= 0.0396 #0.0154321
    T0=1/np.sqrt(2)
    gstarHT=106.75
    gdegHT=gstarHT*np.pi*np.pi/90.
    HT=hye.high_T_model(gammaHT,T0,alphaHT,lambdaHT,gdegHT)
    TN=0.80
    strength=HT.strength_theta(TN)
    print('strength', strength)

    idstring='HT_str_{:}'.format(strength)
    phi_b=HT.phi_b(TN)
    phi_b_decimal=(dc.Decimal(HT.phi_b(TN)))



#Set to true to save a plot
make_plots=True

# Where to save the plot, and where to save the array.
# os/us will be appended for best overshot / undershot
# and then .pdf or .txt respectively
plot_path='./droplet_profile_plot_{:}'.format(idstring)
array_path='./droplet_profile_{:}'.format(idstring)


##################################
# Overplot tanh? 
##################################

#This is our tanh plotting function
def our_tanh(r,R_c, le):
    return phi_b/2.*(1.+np.tanh((r-le+R_c)/l_wall))

def gauss(r,R_c,phi_0):
    return phi_0*np.exp(-r*r/(2*R_c*R_c))
# Set to True to plot the kink tanh solution over our best overshot/undershot
plot_tanh=True
plot_gauss=True


###################################
#Numerical specifications
###################################

    
# Rmin is a small non zero number so that the 1/r does not blow up,
# this is where we specify what phi and pi are as boundary conditions
R_min=0.0000000001
# We integrate out towards Rmax, so this needs to be bigger than the
# critical radius by a way, it is also what we will plot out to/save
# into the .txt file
R_max=400.
# This is the stepsize that we use to advance towards Rmax
step_size=0.05
#Maximum shoot attempts:
steps_max=10000



# Negative tol is how far below 0 we want phi to be to classify an overshoot
neg_tol=-2*phi_b


#################################
# Initial condtions specification
#################################


#Y_0 is our array of phi and pi=dphi/dr, Y_0[0]=phi, Y_0[1]=pi
#This is our initial guess
Y_0=[phi_b_decimal/dc.Decimal(2),0.]
#These represent the outer edges for phi which we then bisect with Y_0[0]
phi_l=dc.Decimal(0) 
phi_r=phi_b_decimal



#Store best undershot and best overshot

Y_bus=[dc.Decimal(1),0.]
Y_bos=[dc.Decimal(1),0.]


def deriv(r,Ys):
    dY=np.zeros(2)
    dY[0]=Ys[1]
    if use_bag==True:
        dY[1]=bag.dV_dphi(Ys[0],TN)-2*Ys[1]/r
    else:
        dY[1]=HT.dV_dphi(Ys[0],TN)-2*Ys[1]/r
    return dY


# This function takes an initial value for phi and pi,
# and tells us if we overshot or undershot

def find_overshot_or_undershot(Y_i):
    if verbose==True:
        print Y_i
    odesolver=sc.ode(deriv)
    # Can probably mess around with these options to do better
    # but it seemed to work fine for me.
    odesolver.set_integrator('dopri5') 
    odesolver.set_initial_value(Y_i,R_min)
    phi_r_old=Y_i[0]
    pi_r_old=Y_i[1]
    while(odesolver.successful() and odesolver.t<R_max):
        phi_r_tmp,pi_r_tmp=odesolver.integrate(odesolver.t+step_size)
        if (odesolver.t>10*step_size and phi_r_tmp>phi_r_old):
            #Undershot
            if verbose==True:
                print 'undershot'
            Y_bus[:]=Y_i[:]
            score=1
            return score
        elif (phi_r_tmp<neg_tol):
            #Overshot
            if verbose==True:
                print 'overshot'
            Y_bos[:]=Y_i[:]
            score=-1
            return score
        phi_r_old=phi_r_tmp
        pi_r_old=pi_r_tmp
    score = 0
    print 'integrated to R_max phi_r_max={}'.format(phi_r_tmp)
    return score

# Number of shoot attempts 
step=0 

# Keep track of whether we have undershot, overshot, or integrated all the way
# to Rmax without problems
score=2 
########################################################
#Main loop
########################################################

while(score!=0):
    step+=1
    if verbose==True:
        print step
    Y_0_old=Y_0[0]
    score=find_overshot_or_undershot(Y_0)
    if(score==1):
        phi_l=Y_0[0]
        Y_0[0]=(phi_r + phi_l)/dc.Decimal(2)
        if verbose==True:
            print 'Not far enough'
    elif (score==-1):
        phi_r=Y_0[0]
        Y_0[0]=(phi_l + phi_r)/dc.Decimal(2)
        if verbose==True:
            print 'Too far'
    if(step>steps_max): #break if we go above max steps
        print 'Too many steps'
        break
    # If same inputs of Y_0 twice this means we have reached maximum precision.
    if (Y_0[0]==Y_0_old and step>5): 
        print 'Reached maximum precision'
        break


########################################################
#Now we want to save/plot our best attempt for undershot and overshot
########################################################

if verbose==True:
    print Y_bus , Y_bos, Y_0
# Thin wall definition of critical radius
R_cs_thin=[]
# Radius at which phi is at exp(-1/2.) times its initial value 
R_cs_gauss=[]
# Inner part of the wall,
l_wall_inners=[]
# Outer part of the wall.
l_wall_outers=[]
phi_0s=[]

fig=plt.figure()
# Do this for best undershoot and best overshoot values.

# Legth of the simulation
le = 10000

for Y,string in zip([Y_bus,Y_bos],['us','os']):
    phi_profile=[]
    pi_profile=[]
    r_values=[]
    odesolver=sc.ode(deriv)
    odesolver.set_integrator('dopri5')
    odesolver.set_initial_value(Y,R_min)
    while(odesolver.successful() and odesolver.t<R_max):
        phi_tmp,pi_tmp=odesolver.integrate(odesolver.t+step_size)
        phi_profile.append(phi_tmp)
        pi_profile.append(pi_tmp)
        r_values.append(odesolver.t)
    r_values=np.array(r_values)
    #print phi_profile[0]/phi_b
    #print(phi_profile)
    R_cs_thin.append(next(r_values[i] for i,v in enumerate(phi_profile)
                              if v<phi_b/2.))
    l_wall_inners.append(next(r_values[i] for i,v in enumerate(phi_profile)
                                  if v<phi_b*(1 - np.tanh(-1/2.))/2.))
    l_wall_outers.append(next(r_values[i] for i,v in enumerate(phi_profile)
                                  if v<phi_b*(1 - np.tanh(1/2.))/2.))

    R_cs_gauss.append(next(r_values[i] for i,v in enumerate(phi_profile)
                               if v<phi_profile[0]*np.exp(-1/2.)))
    phi_0s.append(phi_profile[0])
    if (make_plots==True): #Make the plot
        ax=fig.add_subplot(111)
        ax.plot(r_values,phi_profile/phi_b,
                    label=r'$\phi_{'+string+'}$')
        if string=='os':
            R_c_thin=(R_cs_thin[0] + R_cs_thin[1])/2.
            l_wall=((l_wall_outers[0] + l_wall_outers[1])
                    - (l_wall_inners[0] + l_wall_inners[1]))/2.
            R_c_gauss=np.average(R_cs_gauss)
            phi_0=np.average(phi_0s)
            print 'l_w = {:}'.format(l_wall)
            if plot_tanh==True:
                ax.plot(r_values,
                        [our_tanh(r,R_c_thin, le)/phi_b for r in r_values],
                        label=r'$\phi_{tw}$')
            if plot_gauss==True:
                ax.plot(r_values,
                        [gauss(r,R_c_gauss,phi_0/phi_b) for r in r_values]
                        , label='$\phi_{gs}$')
            print('phi(r=0) = {:}'.format(phi_0))
            print('R_c_gauss = {:}'.format(R_c_gauss))
        ax.legend()
        ax.set_xlabel(r'$r T_c$')
        ax.set_ylim([-1.,1.5])
        ax.set_xlim([0,R_max])
        ax.set_ylabel(r'$\phi/\phi_b$')

    #Print rho_l, rho_in, rho_out
    rho_l=next(r_values[i] for i,v in enumerate(phi_profile)
                              if v<0.5*phi_profile[0])
    rho_in=next(r_values[i] for i,v in enumerate(phi_profile)
                              if v<0.75*phi_profile[0])
    rho_out=next(r_values[i] for i,v in enumerate(phi_profile)
                              if v<0.25*phi_profile[0])

    print 'rho_l = {:}'.format(rho_l)
    print 'rho_in = {:}'.format(rho_in)
    print 'rho_out = {:}'.format(rho_out)
    print 'l_0 = {:}'.format(rho_out - rho_in)
    
    #Save array of rvalues \t phivalues
    with open('{}{}.txt'.format(array_path,string),'w') as file:
        for i in range(len(r_values)):
            file.write('{:}\t{:}\n'.format(r_values[i],phi_profile[i]))

plt.tight_layout()
fig.savefig('{:}.pdf'.format(plot_path))
print 'R_c_thin = {:}'.format(R_c_thin)

if use_bag==True:
    print('A', 9/2*gamm*lamb/alph**2)
#else:
 #   print('A', 9/2*gammaHT*lambdaHT/alphaHT**2)
print('T_n', TN)
print('strength', strength)

if use_bag == True:
    print(bag.__str__())
    print('dabya', bag.da()/bag.a(0))
    print('phib', phi_b)
else:
    print(HT.__str__())
    print('dabya', HT.da(1)/HT.a(0,1))  # at Tcrit
    print('phib', phi_b)
