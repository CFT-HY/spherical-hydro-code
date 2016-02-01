import numpy, sys
from scipy import interpolate
'''
Simple function that uses predictions for eta and bubble wall velocities derived from simulations 
to find the eta value that corresponds to the velocity of the bubble wall for a given time.
The function returns the bubble wall velocity that corresponds to the given friction parameter eta.
It finds this using a linear interpolation of the data from simulations.
It also takes the location of a file which contains all of the bubble wall velocities
and corresponding friction parameters for a range of simulations. 
The format of this file should be two columns where the first column corresponds to the 
friction parameter and the second to the corresponding bubble wall velocity.

'''

def VwallForEta(Eta,filename):
    ### Eta and corresponding velocity of bubble wall values from our simulations.
    
    File=open(filename)
    
    lines=File.readlines()
    
    eta=numpy.zeros(len(lines)-1)
    
    vwall=numpy.zeros(len(lines)-1)
    
    for i in range(len(lines)-1):
        eta[i]=float(lines[i+1].split()[0])        
        vwall[i]=float(lines[i+1].split()[1])        
        
        
    try:
        if Eta<min(eta) or Eta>max(eta):
            sys.stderr.write('Error: please enter a friction parameter between '+ str(min(eta)) + ' and ' +  str(max(eta)) + '\n')
            return numpy.nan
        else:
            F=interpolate.interp1d(eta,vwall,kind=3, assume_sorted=False)
            return F(Eta) 
    except TypeError:
        sys.stderr.write('Error: eta must be of type float\n')
        return numpy.nan


### Allows us to call EtaForVwall from the command line.
    
if __name__ == '__main__':
    if not len(sys.argv)==3:
        sys.stderr.write('Error: Please call VwallForEtaGivenTime with the desired friction parameter as a float the filename containing the specified vwall and eta parameters to be interpolated.\n')
    try:
        Eta=float(sys.argv[1])
        Vwall=VwallForEta(Eta,sys.argv[2])
        print Vwall
    except TypeError:
        sys.stderr.write('Error: eta parameter must be of type float\n')        
    except ValueError:
        sys.stderr.write('Error: eta parameter must be of type float\n')
                
