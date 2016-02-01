import numpy, sys
from scipy import interpolate
'''
Simple function that uses predictions for eta and bubble wall velocities derived from simulations 
to find the eta value that corresponds to the velocity of the bubble wall for a given time.
The function takes the desired bubble wall velocity and returns the corresponding value of eta, 
which it finds using a linear interpolation of the data from simulations.
It also takes the location of a file which contains all of the bubble wall velocities
and corresponding friction parameters for a range of simulations. 
The format of this file should be two columns where the first column corresponds to the 
friction parameter and the second to the corresponding bubble wall velocity.

'''

def EtaForVwall(Vwall,filename):
    ### Eta and corresponding velocity of bubble wall values from our simulations.
    
    File=open(filename)
    
    lines=File.readlines()
    
    Eta=numpy.zeros(len(lines)-1)
    
    vwall=numpy.zeros(len(lines)-1)
    
    for i in range(len(lines)-1):
        Eta[i]=float(lines[i+1].split()[0])        
        vwall[i]=float(lines[i+1].split()[1])        
        
        
    try:
        if Vwall<min(vwall) or Vwall>max(vwall):
            sys.stderr.write('Error: please enter a velocity between '+ str(min(vwall)) + ' and ' +  str(max(vwall)) + '\n')
            return numpy.nan
        else:
            F=interpolate.interp1d(vwall,Eta,kind=1, assume_sorted=False)
            return F(Vwall) 
    except TypeError:
        sys.stderr.write('Error: bubble wall velocity must be of type float\n')
        return numpy.nan


### Allows us to call EtaForVwall from the command line.
    
if __name__ == '__main__':
    if not len(sys.argv)==3:
        sys.stderr.write('Error: Please call EtaForVwallGivenTime with the desired bubble velocity as a float the filename containing the specified vwall and eta parameters to be interpolated.\n')
    try:
        Vwall=float(sys.argv[1])
        Eta=EtaForVwall(Vwall,sys.argv[2])
        print Eta
    except TypeError:
        sys.stderr.write('Error: bubble wall velocity must be of type float\n')        
    except ValueError:
        sys.stderr.write('Error: bubble wall velocity must be of type float\n')
                
