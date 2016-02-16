import numpy, sys
from scipy import interpolate

'''
Function returns the a function that interpolates to find the corresponding friction parameter to a specified time of 
bubble collision, and bubble wall velocity. 
The lattice spacing dx must be specified and passed to EtaInterp.
The time must be specified and passed to EtaInterp
The location of a file containing the bubble wall velocities of a group of simulations must be passed as the second argument.
The file must contain the information of the simulations organised in the following way:

First line giving the number seperate of friction parameter values, then the number of seperate time values, then the number of seperate lattice spacing values.
Second line giving the value of each friction parameter in a list seperated by whitespace (e.g tabs).
Third line giving the value of each time in a list.
Fourth line giving the value of each lattice spacing in a list.
Fifth line giving the bubble wall velocities at each lattice spacing, friction parameter value and time.

These will be a running stream of numbers, organised such that it starts at the first lattice spacing, and the first friction parameter value, then give the value for each time in succession from early to late.
Then it moves on to the next friction parameter giving the value for each time in succession.
Once it has cycled through all the friction parameters it will move onto the next lattice spacing.
'''

def EtaInterp(dx,time,filename,return_indices=False):


    #Open the file and read in all the lines into lines.

    File=open(filename)

    lines=File.readlines()

    #These are the number of dx, Eta, and time entries.
    N_dx=int(lines[0].split()[0])
    
    N_Eta=int(lines[0].split()[1])

    N_times=int(lines[0].split()[2])

    #Now we read in each entry of dx, Eta and time.
    Dx=numpy.zeros(N_dx)

    for i in range(N_dx):
        Dx[i]=float(lines[1].split()[i])

    #Quickly check if the dx given is one that has been simulated.
    if float(dx) not in Dx:
        sys.stderr.write('Error please specify dx to be one of the following: \n'+lines[1]+ '\n')
        return numpy.nan


    Eta=numpy.zeros(N_Eta)

    for j in range(N_Eta):
        Eta[j]=float(lines[2].split()[j])
        

    times=numpy.zeros(N_times)

    for k in range(N_times):
        times[k]=float(lines[3].split()[k])

    #Quickly check if the time given is one that has been extracted.

    if float(time) not in times:
        sys.stderr.write('Error please specify dx to be one of the following: \n'+lines[2]+ '\n')
        return numpy.nan


    #This is definitely horribly inefficient but thinking about this hurt my brain so I decided to store all values for each point in the function space in this array.
    
    Points=numpy.zeros((N_dx,N_Eta,N_times,4))
    
    for i in range(N_dx):
        Points[i,:,:,0]=Dx[i]

    for j in range(N_Eta):
        Points[:,j,:,1]=Eta[j]

    for k in range(N_times):
        Points[:,:,k,2]=times[k]


    # Read in all the bubble wall velocities.

    BubbleWallVel=numpy.zeros((N_dx,N_Eta,N_times))

    count=0
    Velocities=lines[4].split()
    for i in range(N_dx):
        for j in range(N_Eta):
            for k in range(N_times):
                BubbleWallVel[i,j,k]=float(Velocities[count])
                Points[i,j,k,3]=BubbleWallVel[i,j,k]
                count+=1
    
    #Find the index corresponding to the selected dx interval

    Dx_index=numpy.where(Dx==float(dx))

    t_index=numpy.where(times==float(time))


    #Return the interpolation functions.
    EtaForVwall=interpolate.interp1d(Points[Dx_index,:,t_index,3].flatten(),Points[Dx_index,:,t_index,1].flatten(),kind='linear')
    
    VwallForEta=interpolate.interp1d(Points[Dx_index,:,t_index,1].flatten(),Points[Dx_index,:,t_index,3].flatten(),kind='linear')

    if return_indices==True:
        return EtaForVwall,VwallForEta,Dx_index,t_index

    else:
        return EtaForVwall,VwallForEta
