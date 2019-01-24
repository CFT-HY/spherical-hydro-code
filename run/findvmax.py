import sys, os, numpy

#Simple function that when given the filename of a .txt file produced by extract.py for a simulation timestep will find the 
#peak of the velocity profile. It returns the value of the velocity profile at the peak and the 
#position of the peak (in units of R/t)
def findvmax(filename):
    #print filename
    lines=[]
    
    
    with open(filename,"r") as ins:
        for line in ins:
            lines.append(line)

    xpos=[]
    vel_value=[]
    t=float(lines[0])
    
    for line in lines[1:]:
        xpos.append(float(line.split()[0]))
        vel_value.append(float(line.split()[1]))
    
    #Gives the peak of velocity profile
    vmax=max(vel_value)
    #Gives us where in the array this peak occurs
    maxindex=vel_value.index(vmax)
  
    #Gives us the position where the peak occurs
    xmax=xpos[maxindex]

    #Gives us the position where the peak occurs as R/t
    RadiusDividedByTime=xmax/t

    return vmax, RadiusDividedByTime

if __name__=='__main__':
    vmax,vw=findvmax(sys.argv[1])
    print(vmax,vw)
