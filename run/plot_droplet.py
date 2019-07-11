
from __future__ import division
#for virtual terminal use:
import matplotlib
matplotlib.use('Agg')
import sys
import numpy as np
import pylab as pl
import matplotlib.pyplot as plt
import hydro_eos as hye
import time
plt.style.use('classic')

start = time.time()

#---------------------------------------------------------------------

# get the extracted data from the current folder
# n.b. m != 0

def get_data(m):
    
    name1 = 'data-extracted.'
    label = '%05d' %m
    name2 = '.txt'
    filename = name1 + label + name2
    f = open(filename, 'r')
    data = f.readlines()

    t = data[0]
    n = len(data)-1
    r = np.zeros(n)
    v = np.zeros(n)
    phi = np.zeros(n)
    T = np.zeros(n)
    tt = np.zeros(n)
    for i in range(n):
        tt[i] = t

    for i in range(n):
        cols = data[i+1].split()
        r[i] = float(cols[0])
        v[i] = float(cols[1])
        phi[i] = float(cols[2])
        T[i] = float(cols[3])
    xi = np.divide(r, tt)
    f.close()

    return(t, r, xi, v, phi, T)

#---------------------------------------------------------------------    

m = 999
d = 50

#m = 99
#d = 10

# ordinary plots, with gradient

#num_plots = int(m/d) + 1
#colormap = plt.cm.Blues
#plt.gca().set_color_cycle([colormap(i) for i in np.linspace(0.2, 1., 
#          num_plots)])
i = 1
while (i <= m):
    (t, r, xi, v, phi, T) = get_data(i)
    plt.plot(r, v, '-b')
    i += d
    if (i > m):
        break  

##plt.plot((0, 1), (0, 0), 'k-')
plt.xlabel(r'$r$', fontsize = 16)
plt.ylabel(r'$v$', fontsize =16)
#pl.xlim(0,1)
plt.title(r'Fluid velocity evolution')
plt.savefig('plot_velo.png')
plt.close()

###sys.exit()

##plt.ylabel(r'$v$', fontsizplt.gca().set_color_cycle([colormap(i) for i in np.linspace(0.2, 1., 
##          num_plots)])

i = 1
while (i <= m):
    (t, r, xi, v, phi, T) = get_data(i)
    plt.plot(r, phi, '-g')
    i += d
    if (i > m):
        break
plt.xlabel(r'$r$', fontsize = 16)
plt.ylabel(r'$\phi$', fontsize =16)
plt.title('Field evolution')
plt.savefig('plot_field.png')
plt.close()

##plt.gca().set_color_cycle([colormap(i) for i in np.linspace(0.2, 1.,                                       num_plots)])

i = 1
while (i <= m):
    (t, r, xi, v, phi, T) = get_data(i)
    plt.plot(r, T, color='tab:blue')
    i += d
    if (i > m):
        break
plt.xlabel(r'$r$', fontsize = 16)
plt.ylabel(r'$T$', fontsize =16)
plt.title(r'Temperature evolution')
plt.savefig('plot_temp.png')
plt.close()

##plt.gca().set_color_cycle([colormap(i) for i in np.linspace(0.2, 1., 
##          num_plots)])

gstar = 106.75 #34.25
gdeg = gstar*np.pi**2/90
A = 0.5*(2./9.)
l_w = 2.          # thin wall ansatz
dgdeg = gdeg*0.0067  # gdeg*dabya
phi_b = 2*np.sqrt(6*dgdeg)/np.sqrt((3-np.sqrt(1-4*A)-12*A)/(
        (1-4*A)*l_w*l_w))
lamb = (1+np.sqrt(1-4*A))*(1+np.sqrt(1-4*A))/(2*phi_b*phi_b*
                                                l_w*l_w*(1+np.sqrt(1-4*A)-4*A))
alph = 2*phi_b*lamb/(1+np.sqrt(1-4*A))
gamm = A*alph*alph/lamb
x = hye.bag_model(gamm, alph, lamb, gdeg)
i = 1
while (i <= m):
    (t, r, xi, v, phi, T) = get_data(i)
    p = x.pressure(phi, T)
    plt.plot(r, p, '-c')
    i += d
    if (i > m):
        break
plt.xlabel(r'$r$', fontsize = 16)
plt.ylabel(r'$p$', fontsize =16)
plt.title(r'Pressure evolution')
plt.savefig('plot_press.png', dpi = 200)
plt.close()

#---------------------------------------------------------------------

###sys.exit()     # for testing

# separate plots, with subplots, for ffmpeg
# ffmpeg -r 24 -i plot_droplet_%05d.png -vcodec libx264 -preset slow
#        -crf 23 -acodec none -pix_fmt yuv420p -r 24 a_movie.mp4
# xdg-open a_movie.mp4
# also useful: > watch sensors, tends to be a bit intense

i = 1
while (i <= m):
    
    f, (ax1, ax3) = plt.subplots(2, sharex = True)
    # f, (ax1, ax2, ax3) = plt.subplots(3, sharex = True)
    (t, r, xi, v, phi, T) = get_data(i)
    p = x.pressure(phi, T)

    # Check where p is negative:
    #np.where(p < 0)
    # normalize to match with T
    #p_norm = np.power(p/a, 1/4)
    
    ax1.plot(r, v, '-b')
    label = '%.1f' %(float(t))
    number = '%05d' %i
    #ax1.set_xlim(0, 5000)
    ax1.set_ylim(-1, 1)
    #ax1.set_ylim(-0.02, 0.02)
    ax1.set_title('t = ' + label)
    ax1.set_ylabel(r'$v$', fontsize =16, color = 'blue')

    ax2 = ax1.twinx()  #
    ax2.plot(r, phi / phi_b, '-g')
    ax2.set_ylim(-0.1, 1.1)
    ax2.set_ylabel(r'$\phi / \phi_b$', fontsize =16, color = 'green')

    ax3.plot(r, p, '-c')
    #ax3.set_ylim(-0.005, 0.1)
    ax3.set_ylim(-0.2, 0.8)
    ax3.set_xlabel(r'$r$', fontsize = 16)
    ax3.set_ylabel(r'$p / T_c^4$', fontsize =16)

    ax4 = ax3.twinx()
    colour = 'tab:blue'
    ax4.set_ylim(0, 0.8)
    #ax4.set_ylim(0.44, 0.46)
    #ax4.set_ylabel(r'$ [ \frac{90 p}{\pi^2 g_\star T_c^4} ]^{1/4}$', fontsize = 16, color = color)
    ax4.set_ylabel(r'$T / T_c$', fontsize = 16, color = colour)
    ax4.plot(r, T, color = colour)

    f.tight_layout()
    figname = 'plot_droplet_'
    ext = '.png'
    plt.savefig(figname + number + ext, dpi = 200)
    plt.close()
    i += 1

#---------------------------------------------------------------------

stop = time.time()
print('time', stop-start)
