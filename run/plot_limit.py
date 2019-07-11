#!/usr/bin/env python3
from __future__ import division
# for virtual terminal use:
#import matplotlib
#matplotlib.use('Agg')
import sys
import numpy as np
import pylab as pl
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib as mpl
import hydro_eos as hye
import time
import os
plt.style.use('classic')
cwd = os.getcwd()
start = time.time()

time = 999
#---------------------------------------------------------------------

# get the extracted data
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
#d = 40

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

# compatrison plots blah

#time = 1.0

#num_plots = int(m/d) + 1
#colormap = plt.cm.Blues
#plt.gca().set_color_cycle([colormap(i) for i in np.linspace(0.2, 1., 
#          num_plots)])

# Set the default color cycle
ax0 = plt.subplot2grid((1,2), (0,0))
ax1 = plt.subplot2grid((1,2), (0,1))
#ax2 = plt.subplot2grid((3,2), (1,0))
#ax3 = plt.subplot2grid()

s = '/data/ew_droplet/origin/a-1/'
#while (i <= m):
(t, r, xi, v, phi, T) = get_data(s, time)
ax0.plot(r, v, '-b')
ax1.plot(r, phi, '-b')
#i += d
 #   if (i > m):
  #      break 
#i = 1
'''
s = '/data/ew_droplet/origin/a-0.5/'
colour = 'xkcd:cyan'
(t, r, xi, v, phi, T) = get_data(s, time)
ax0.plot(r, v, color=colour)
ax1.plot(r, phi, color=colour)

s = '/data/ew_droplet/origin/a-0.1/'
(t, r, xi, v, phi, T) = get_data(s, time)
ax0.plot(r, v, '-r')
ax1.plot(r, phi, '-r')

s = '/data/ew_droplet/origin/a-0.01/'
(t, r, xi, v, phi, T) = get_data(s, time)
ax0.plot(r, v, '-m')
ax1.plot(r, phi, '-m')
'''
s = '/data/ew_droplet/origin/a-0.00001/'
colour = 'xkcd:teal'
(t, r, xi, v, phi, T) = get_data(s, time)
ax0.plot(r, v, color=colour)
ax1.plot(r, phi, color=colour)
'''
s = '/data/ew_droplet/disctest/xxwall-0/'
colour = 'xkcd:aqua'
(t, r, xi, v, phi, T) = get_data(s, time)
ax0.plot(r, v, color=colour)
ax1.plot(r, phi, color=colour)

s = '/data/ew_droplet/disctest/0-xxwall-0/'
colour = 'xkcd:lavender'
(t, r, xi, v, phi, T) = get_data(s, time)
ax0.plot(r, v, color=colour)
ax1.plot(r, phi, color=colour)

s = '/data/ew_droplet/disctest/0-xxwall-1/'
colour = 'xkcd:violet'
(t, r, xi, v, phi, T) = get_data(s, time)
ax0.plot(r, v, color=colour)
ax1.plot(r, phi, color=colour)
'''

ax0.set_xlabel(r'$r$', fontsize=16)
#ax0.set_xlim(0.0, 10)
ax0.set_ylabel(r'$v$', fontsize=16)
#ax0.set_ylim(-0.2, 0.2)
#ax0.set_title(r'Coefficient 1.0')
ax0.margins(0)

ax1.margins(0)
ax1.set_xlabel(r'$r$', fontsize=16)
#ax1.set_xlim(-1.0, 10)
ax1.set_ylabel(r'$\phi$', fontsize=16)
#ax1.set_ylim(-0.2, 0.2)
#ax1.set_title(r'Coefficient 0.0')
blue_patch = mpatches.Patch(color='blue', label=                                                                                                                  
                            #r'coeff = 1.0, dx = 1.0')
                            r'coeff 1.0')
                            #r'$\alpha = %5.3f$, $\eta = %7.5f$ ' % (alph[1], eta[1]))                                                                            
green_patch = mpatches.Patch(color='xkcd:cyan', label=                                                                                                       
                             r'coeff 0.5')
                             #r'coeff = 0.0, dx = 1.0')
cyan = mpatches.Patch(color='red', label=
                      #r'coeff = 1.0, dx = 0.5')
                      r'coeff 0.1')
                      #r'As blue, xe = xc')
mag = mpatches.Patch(color='magenta', label =
                     #r'coeff = 0.0, dx = 0.5')
                     r'coeff 0.01')
                     #r'As cyan, xe = xc')
teal = mpatches.Patch(color='xkcd:teal', label =
                      r'coeff 0.00001')
                      #r'As blue, sign changed')
aqua = mpatches.Patch(color='xkcd:aqua', label = r'As cyan, sign changed')
ax1.legend(handles=[blue_patch, teal],
           loc='lower right', fontsize=8)
plt.tight_layout()
plt.savefig('plot_lcf_%f.png' %time, dpi=1200)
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
