import numpy, sys
from scipy import interpolate
'''
Simple function that uses predictions for eta and bubble wall velocities derived from simulations 
to find the eta value that corresponds to the velocity of the bubble wall once it settles into its 
assymptotic solution.
The function takes the desired bubble wall velocity and returns the corresponding value of eta, 
which it finds using a cubic interpolation of the data from simulations.
'''
def EtaForVwall(Vwall):
    ### Eta and corresponding velocity of bubble wall values from our simulations.
    
    Eta=numpy.array([0.10, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 1.00, 
                     1.10, 1.20, 1.30, 1.40, 1.50, 1.60, 1.70, 1.80, 1.90, 2.00, 
                     2.25, 2.50, 2.75, 3.00, 3.50, 4.00, 4.50, 5.00, 5.50, 6.00])
    
    
    vwall=numpy.array([0.974688, 0.919488, 0.845088, 0.765588, 0.689112, 0.553138, 0.523212, 
                       0.489862, 0.456012, 0.424012, 0.394762, 0.368438 ,0.344838,
                       0.323712, 0.304762, 0.287712,  0.272338, 0.258388, 0.245712, 
                       0.234162, 0.209312, 0.189012, 0.172138, 0.157938, 0.135338, 
                       0.118238, 0.104812, 0.0940625, 0.0852125, 0.0778375])
    
    try:
        if Vwall<0.0778375 or Vwall>0.9774688:
            sys.stderr.write('Error: please enter a velocity between 0.08 and 0.97\n')
            return numpy.nan
        else:
            F=interpolate.interp1d(vwall,Eta,kind=3, assume_sorted=False)
            return F(Vwall) 
    except TypeError:
        sys.stderr.write('Error: bubble wall velocity must be of type float\n')
        return numpy.nan


### Allows us to call EtaForVwall from the command line.

if __name__ == '__main__':
    if not len(sys.argv)==2:
        sys.stderr.write('Error: Please call EtaForVwall the desired bubble velocity as a float and no other arguments.\n')
    try:
        Vwall=float(sys.argv[1])
        Eta=EtaForVwall(Vwall)
        print Eta
    except TypeError:
        sys.stderr.write('Error: bubble wall velocity must be of type float\n')        
    except ValueError:
        sys.stderr.write('Error: bubble wall velocity must be of type float\n')
