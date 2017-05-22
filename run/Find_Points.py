import numpy, sys

'''
Function reads in all the points of data from a .txt file specified as an argument.
The data should be stored in the .txt as follows:

First line giving the number seperate of friction parameter values, then the number of seperate time values, then the number of seperate lattice spacing values.                                            
Second line giving the value of each friction parameter in a list seperated by whitespace (e.g tabs).                                                                                                       
Third line giving the value of each time in a list.                                                                                                                                                         
Fourth line giving the value of each lattice spacing in a list.                                                                                                                                             
Fifth line giving the bubble wall velocities at each lattice spacing, friction parameter value and time.                                                                                                    

These will be a running stream of numbers, organised such that it starts at the first lattice spacing, and the first friction parameter value, then give the value for each time in succession from early to 
late.                                                                                                                                                                                                       
Then it moves on to the next friction parameter giving the value for each time in succession.                                                                                                               
Once it has cycled through all the friction parameters it will move onto the next lattice spacing. 

Find Points returns an array of shape (n_dx,n_eta,n_times,4), where Points[i,j,k]=[dx[i],eta[j],time[k],bubble wall velocity[i,j,k]]
'''

def Find_Points(filename):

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

    Eta=numpy.zeros(N_Eta)

    for j in range(N_Eta):
        Eta[j]=float(lines[2].split()[j])


    times=numpy.zeros(N_times)

    for k in range(N_times):
        times[k]=float(lines[3].split()[k])

    #This is definitely horribly inefficient but thinking about this hurt my brain so I decided to store all values for each point in the function space in this array.                                       

    Points=numpy.zeros((N_dx,N_Eta,N_times,4))

    for i in range(N_dx):
        Points[i,:,:,0]=Dx[i]

    for j in range(N_Eta):
        Points[:,j,:,1]=Eta[j]

    for k in range(N_times):
        Points[:,:,k,2]=times[k]


    # Read in all the bubble wall velocities.                                                                                                                                      

    count=0
    Velocities=lines[4].split()
    for i in range(N_dx):
        for j in range(N_Eta):
            for k in range(N_times):
                Points[i,j,k,3]=float(Velocities[count])
                count+=1

    return Points
