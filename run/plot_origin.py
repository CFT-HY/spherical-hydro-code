
from __future__ import division
# for virtual terminal use:
#import matplotlib
#matplotlib.use('Agg')
import sys
import numpy as np
import pylab as pl
import matplotlib.pyplot as plt
import matplotlib as mpl
import hydro_eos as hye
import time
import os
plt.style.use('classic')
cwd = os.getcwd()
start = time.time()

#---------------------------------------------------------------------

# get the extracted data from the current folder
# n.b. m != 0

def get_data(s, m):
    
    name1 = cwd + s + 'data-extracted.'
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

# parameters

m = 999
d = 40

gstar = 106.75
gdeg = gstar*np.pi*np.pi/90.
A = 0.5*(2./9.)
l_w = 2.          # thin wall ansatz
dgdeg = gdeg*0.0059  # gdeg*dabya
phi_b = 2*np.sqrt(6*dgdeg)/np.sqrt((3-np.sqrt(1-4*A)-12*A)/(
    (1-4*A)*l_w*l_w))
lamb=(1+np.sqrt(1-4*A))*(1+np.sqrt(1-4*A))/(2*phi_b*phi_b*
                                        l_w*l_w*(1+np.sqrt(1-4*A)-4*A))
alph = 2*phi_b*lamb/(1+np.sqrt(1-4*A))
lamb = 0.5*l_w*l_w*(1+np.sqrt(1-4*A)-4*A)*alph*alph
gamm = A*alph*alph/lamb
bag = hye.bag_model(gamm, alph, lamb, gdeg)
phib = bag.phi_b()


#---------------------------------------------------------------------

# ordinary plots, with gradient

num_plots = int(m/d) + 1
colormap = plt.cm.Blues
#plt.gca().set_color_cycle([colormap(i) for i in np.linspace(0.2, 1., 
#          num_plots)])

# Set the default color cycle
mpl.rcParams['axes.color_cycle'] = [colormap(i) for i in np.linspace(0.2, 1., num_plots)]
ax0 = plt.subplot2grid((1,2), (0,0))
ax1 = plt.subplot2grid((1,2), (0,1))

i = 1
s = '/data/ew_droplet/origin/a-1/'
while (i <= m):
    (t, r, xi, v, phi, T) = get_data(s, i)
    ax0.plot(r, v)
    i += d
    if (i > m):
        break 
i = 1
s = '/data/ew_droplet/origin/a-0/'
while (i <= m):
    (t, r, xi, v, phi, T) = get_data(s, i)
    ax1.plot(r, v)
    i += d
    if (i > m):
        break 

ax0.set_xlabel(r'$r$', fontsize=16)
ax0.set_xlim(0.0, 10)
ax0.set_ylabel(r'$v$', fontsize=16)
ax0.set_ylim(-0.2, 0.2)
ax0.set_title(r'Coefficient 1.0')

ax1.set_xlabel(r'$r$', fontsize=16)
ax1.set_xlim(-1.0, 10)
ax1.set_ylabel(r'$v$', fontsize=16)
ax1.set_ylim(-0.2, 0.2)
ax1.set_title(r'Coefficient 0.0')

plt.tight_layout()
plt.savefig('plot_origin.png', dpi=400)
#plt.subplots_adjust()
#plt.tight_layout()
plt.show()

sys.exit()
#-------------------------------------------------------------------------------
plt.gca().set_color_cycle([colormap(i) for i in np.linspace(0.2, 1., 
          num_plots)])

i = 1
while (i <= m):
    (t, r, xi, v, phi, T) = get_data(i)
    plt.plot(r, phi/phib)
    i += d
    if (i > m):
        break
plt.xlabel(r'$r$', fontsize = 16)
plt.ylabel(r'$\phi / \phi_b$', fontsize =16)
plt.title('Field evolution')
plt.savefig('plot_field_droplet.png', dpi = 200)
plt.show()

plt.gca().set_color_cycle([colormap(i) for i in np.linspace(0.2, 1.,                                       num_plots)])

i = 1
while (i <= m):
    (t, r, xi, v, phi, T) = get_data(i)
    plt.plot(r, T)
    i += d
    if (i > m):
        break
plt.xlabel(r'$r$', fontsize = 16)
plt.ylabel(r'$T/T_c$', fontsize =16)
plt.title(r'Temperature evolution')
plt.savefig('plot_temp_droplet.png', dpi = 200)
plt.show()

plt.gca().set_color_cycle([colormap(i) for i in np.linspace(0.2, 1., 
          num_plots)])

i = 1
while (i <= m):
    (t, r, xi, v, phi, T) = get_data(i)
    p = bag.pressure(phi, T)
    plt.plot(r, p)
    i += d
    if (i > m):
        break
plt.xlabel(r'$r$', fontsize = 16)
plt.ylabel(r'$p/T_c^4$', fontsize =16)
plt.title(r'Pressure evolution')
plt.savefig('plot_press_droplet.png', dpi = 200)
plt.show()

sys.exit()     # for testing, setting the axis limits etc

#---------------------------------------------------------------------

# separate plots, with subplots, for ffmpeg
# ffmpeg -r 24 -i plot_droplet_%05d.png -vcodec libx264 -preset slow
#        -crf 23 -acodec none -pix_fmt yuv420p -r 24 a_movie.mp4
# xdg-open a_movie.mp4
# also useful: > watch sensors, tends to be a bit intense

i = 1
while (i <= m):
    
    f, (ax1, ax3) = plt.subplots(2, sharex = True)
    (t, r, xi, v, phi, T) = get_data(i)
    p = bag.pressure(phi, T)
    
    ax1.plot(r, v, '-b')
    label = '%.1f' %(float(t))
    number = '%05d' %i
    ax1.set_ylim(-1, 1)
    ax1.set_title('t = ' + label)
    ax1.set_ylabel(r'$v$', fontsize =16, color = 'blue')

    ax2 = ax1.twinx()  #
    ax2.plot(r, phi / phib, '-g')
    ax2.set_ylim(-0.1, 1.1)
    ax2.set_ylabel(r'$\phi / \phi_b$', fontsize =16, color = 'green')

    ax3.plot(r, p, '-c')
    ax3.set_ylim(-10, 20)
    ax3.set_xlabel(r'$r$', fontsize = 16)
    ax3.set_ylabel(r'$p / T_c^4$', fontsize =16)

    ax4 = ax3.twinx()
    colour = 'tab:blue'
    ax4.set_ylim(0.1, 1.8)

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
