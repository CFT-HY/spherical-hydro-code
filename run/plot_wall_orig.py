
from __future__ import division
# for virtual terminal use:
#import matplotlib
#matplotlib.use('Agg')
import sys
import numpy as np
import pylab as pl
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.gridspec as gridspec
import hydro_eos as hye
import time as thyme
import os
from numpy import diff
from mpl_toolkits.axes_grid1 import make_axes_locatable
plt.style.use('classic')
owd = os.getcwd()

start = thyme.time()

#---------------------------------------------------------------------

# get the extracted data from the directory specified
# n.b. m != 0

def get_data(m, s):

    name0 = owd + s        # directory path
    name1 = 'data-extracted.'
    label = '%05d' %m
    name2 = '.txt'
    filename = name0 + name1 + label + name2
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

def get_curve(s, m, d, bag, token, dabya):

    if (token == False):
        gstar = 106.75
        gdeg = gstar*np.pi**2/90
        A = 0.5*(2./9.)
        l_w = 2.   	  # thin wall ansatz
        dgdeg = gdeg*dabya
        phi_b = 2*np.sqrt(6*dgdeg)/np.sqrt((3-np.sqrt(1-4*A)-12*A)/(
            (1-4*A)*l_w*l_w))
        lamb = (1+np.sqrt(1-4*A))*(1+np.sqrt(1-4*A))/(2*phi_b*phi_b*
                                                l_w*l_w*(1+np.sqrt(1-4*A)-4*A))
        alph = 2*phi_b*lamb/(1+np.sqrt(1-4*A))
        gamm = A*alph*alph/lamb
        x = hye.bag_model(gamm, alph, lamb, gdeg)
        phib = x.phi_b()
        #print(phib)
    elif (bag == True):
        gstar = 34.25
        a = gstar*np.pi**2/90
        alph = 0.0426624
        gamm = 0.023906
        lamb =  0.0154321
        x = hye.bag_model(gamm, alph, lamb, a)
        phib = x.phi_b()
    else:
        gstar = 34.25
        a = gstar*np.pi**2/90
        alph =  0.0439205230579
        gamm =  0.05555555555555555
        lamb =  0.015432098765432098
        T0 = 0.70710678118654757
        x = hye.high_T_model(gamm, T0, alph, lamb, a)
        phib = x.phi_b(1)

    i = 1
    dphi = 0.05
    midpoint = []
    time = []
    while (i <= m):
        (t, r, xi, v, phi, T) = get_data(i, s)
        index = np.where((phi < phib/2 + dphi) &
                         (phi > phib/2 - dphi))[0]
        #if (token == False):
         #   print(len(index))
        if (len(index) == 0):
            i += 1
            continue
        index = int((index[0]+index[-1])/2)
        midpoint.append(float(r[index]))
        time.append(float(t))
        i += int(d*0.1)
        if (i > m):
            break
    return time, midpoint

#---------------------------------------------------------------------

ax0 = plt.subplot2grid((2, 2), (0, 0))
#ax1 = plt.subplot2grid((3, 2), (1, 0))
ax2 = plt.subplot2grid((2, 2), (0, 1))
#ax3 = plt.subplot2grid((3, 2), (1, 1))
ax4 = plt.subplot2grid((2, 2), (1, 0))#(2, 0))
ax5 = plt.subplot2grid((2, 2), (1, 1))#(2, 1))

(time, midpoint) = get_curve('/data/droplet/alpha-0.003/',
                             999, 50, True, True, 0.05)
ax0.plot(time, midpoint, '-c')
x = time
grad = diff(midpoint) / diff(time)
#print(len(grad))
del time[-1]
ax2.plot(time, grad, '-c')

(time, midpoint) = get_curve('/data/droplet/alpha-0.5/L-5000/Rc-2100/',
                             999, 50, True, True, 0.05)
ax0.plot(time, midpoint, '-b')
grad = diff(midpoint) / diff(time)
del time[-1]
ax2.plot(time, grad, '-b')

'''
(time, midpoint) = get_curve('/data/bag_tanh/alpha-0.003/eta-0.243/',
                             99, 10, True, True, 0.05)
ax1.plot(time, midpoint, '-m')
y = time
grad = diff(midpoint) / diff(time)
del time[-1]
ax3.plot(time, grad, '-m')

(time, midpoint) = get_curve('/data/bag_tanh/alpha-0.5/init_default/',
                             99, 10, True, True, 0.05)
ax1.plot(time, midpoint, '-r')
grad = diff(midpoint) / diff(time)
del time[-1]
ax3.plot(time, grad, '-r')
'''

(time, midpoint) = get_curve('/data/droplet/high-T/eta-1.0/',
                             999, 50, False, True, 0.05)
ax0.plot(time, midpoint, '-g')
grad = diff(midpoint) / diff(time)
del time[-1]
ax2.plot(time, grad, '-g')

'''
(time, midpoint) = get_curve('/data/kurki-paper/eta-1.0/',
                             800, 50, False, True, 0.05)
ax1.plot(time, midpoint, color='tab:blue')
z = time
grad = diff(midpoint) / diff(time)
del time[-1]
ax3.plot(time, grad, color='tab:blue')
#(time, midpoint) = get_curve('/data/droplet/dabya-0.11/', 999, 50, True, True)
#ax2.plot(time, midpoint, '-k')
'''


(time, midpoint) = get_curve(#'/data/ew_droplet/alpha-0.5/dabya-0.0067/',
        '/data/ew_droplet/d1-a2/',
                             999, 50, True, False, 0.0067)
ax4.plot(time, midpoint, color='xkcd:aqua')
grad = diff(midpoint) / diff(time)
del time[-1]
ax5.plot(time, grad, color='xkcd:aqua')

(time, midpoint) = get_curve(#'/data/ew_droplet/alpha-0.5/dabya-0.0186/',
        '/data/ew_droplet/d2-a2/',
                             999, 50, True, False, 0.0186)
ax4.plot(time, midpoint, color='xkcd:azure')
grad = diff(midpoint) / diff(time)
del time[-1]
ax5.plot(time, grad, color='xkcd:azure')

(time, midpoint) = get_curve(#'/data/ew_droplet/alpha-0.05/dabya-0.0067/',
        '/data/ew_droplet/d1-a1/',
                             999, 50, True, False, 0.0067)
ax4.plot(time, midpoint, color='xkcd:indigo')
grad = diff(midpoint) / diff(time)
del time[-1]
ax5.plot(time, grad, color='xkcd:indigo')

(time, midpoint) = get_curve(#'/data/ew_droplet/alpha-0.05/dabya-0.0186/',
        '/data/ew_droplet/d2-a1/',
                             999, 50, True, False, 0.0186)
ax4.plot(time, midpoint, color='xkcd:violet')
grad = diff(midpoint) / diff(time)
del time[-1]
ax5.plot(time, grad, color='xkcd:violet')

ax0.set_xlabel(r'$t$', fontsize = 16)
ax0.set_ylabel(r'$r$', fontsize =16)
ax0.set_xticks(np.arange(0, max(x)+1, 1000.0))
ax0.set_xlim(min(x), max(x)+1)
ax0.set_ylim(0, 5000)

ax2.set_xticks(np.arange(0, max(x)+1, 1000.0))
ax2.set_xlim(min(x), max(x)+1)
ax2.set_xlim(0, max(x)-50)
ax2.set_ylim(-0.6, 0.6)
ax2.set_xlabel(r'$t$', fontsize = 16)
ax2.set_ylabel(r'$\dot{ r }$', fontsize =16)

'''
ax1.set_ylabel(r'$r$', fontsize = 16)
ax1.set_xlabel(r'$t$', fontsize = 16)
ax1.set_xticks(np.arange(0, max(y)+1, 1000.0))
ax1.set_xlim(min(y), max(y)+1)
ax1.set_ylim(0, 5000)

ax3.set_xticks(np.arange(0, max(y)+1, 1000.0))
ax3.set_xlim(min(y), max(y)+1)
ax3.set_ylim(-0.6, 0.6)
ax3.set_xlim(2*50, max(x)-2*50)
ax3.set_xlabel(r'$t$', fontsize = 16)
ax3.set_ylabel(r'$\dot{ r }$', fontsize =16)
'''

ax4.set_xlabel(r'$t$', fontsize = 16)
ax4.set_ylabel(r'$r$', fontsize = 16)
ax4.set_xticks(np.arange(0, max(time)+1, 2000.0))
ax4.set_xlim(min(time), max(time)+1)

ax5.set_xticks(np.arange(0, max(time)+1, 2000.0))
ax5.set_xlim(min(time), max(time)+1)
ax5.set_xlim(0, max(time))
ax5.set_ylim(-0.6, 0.6)
ax5.set_xlabel(r'$t$', fontsize = 16)
ax5.set_ylabel(r'$\dot{ r }$', fontsize =16)
#ax4.set_ylim(0, 5000)

ax0.set_title(
    r'   $r(t)$, where $\phi(r) \approx \phi_b /2$, i.e. the location of the wall wrt time')
ax2.set_title('The corresponding wall velocities')
#ax4.set_title(
#    r'   $\eta = 3.5$, $\sigma \approx 21.6$, $R_c = 5480$, $L = 10 000$')

cyan_patch = mpatches.Patch(color='cyan', label=
                            r'Bag, droplet, $\alpha = 0.003$')  # good
blue_patch = mpatches.Patch(color='blue', label=
                            r'Bag, droplet, $\alpha = 0.5$')    # good
green_patch = mpatches.Patch(color='green', label=
                             r'HT, droplet, $\alpha = 0.003$')
mag_patch = mpatches.Patch(color='magenta', label=
                           r'Bag, tanh-bubble, $\alpha = 0.003$')  # good
red_patch = mpatches.Patch(color='red', label=
                           r'Bag, tanh-bubble, $\alpha = 0.5$')        # good
yel_patch = mpatches.Patch(color='tab:blue', label=
                           r'HT, gaussian bubble, $\alpha = 0.003$')


aqua_patch = mpatches.Patch(color='xkcd:aqua', label=
                            #r'Bag EW, $\eta = 3.5$, $R_c = 7100$')
                            r'Bag EW, $\alpha = 0.5$, $\Delta a / a = 0.0067$')
                            #r'Bag EW, $\alpha = 0.05$, $Delta a / a = 0.0067$'
azur_patch = mpatches.Patch(color='xkcd:azure', label=
                            #r'Bag EW, $\eta = 3.5$, $R_c = 5480$')
                            r'Bag EW, $\alpha = 0.5$, $\Delta a / a = 0.0186$')
indi_patch = mpatches.Patch(color='xkcd:indigo', label=
                            #r'Bag EW, $\eta = 3.5$, $R_c = 2100$')
                            r'Bag EW, $\alpha = 0.05$, $\Delta a / a = 0.0067$')
viol_patch = mpatches.Patch(color='xkcd:violet', label=
                            #r'Bag EW, $\eta = 3.5$, $R_c = 480$')
                            r'Bag EW, $\alpha = 0.05$, $\Delta a / a = 0.0186$')
#key_patch = mpatches.Patch(color='black', label=r'Bag, droplet, $\alpha = 0.5$, $\Delta a /a$ bigger')


ax0.legend(handles=[cyan_patch, blue_patch, green_patch],
           loc='upper right',
           #bbox_to_anchor=(1.1, 1),
           fontsize=10)
'''
ax1.legend(handles=[mag_patch, red_patch, yel_patch], 
           loc='upper left',
          # bbox_to_anchor=(1.05, 1.),
           fontsize=10)
'''
ax4.legend(handles=[aqua_patch, azur_patch,
    indi_patch, viol_patch],
           loc='upper right',
           #bbox_to_anchor=(0.6, 1.1),
           fontsize=10)
#f.tight_layout()
#plt.setp([a.get_xticklabels() for a in f.axes[:-1]], visible=True)

mng = plt.get_current_fig_manager()
mng.full_screen_toggle()
#plt.show()
plt.savefig('plot_wall_cf.png', dpi = 200)
plt.show()

#---------------------------------------------------------------------

# focus on EW droplet, alpha = 0.5

f, (x, xx) = plt.subplots(1, 2)   # rows, columns
(time, midpoint) = get_curve('/data/ew_droplet/d1-a2/',
                             999, 50, True, False, 0.0067)
x.plot(time, midpoint, color='xkcd:darkblue')
grad = diff(midpoint) / diff(time)
del time[-1]
xx.plot(time, grad, color='xkcd:darkblue')

(time, midpoint) = get_curve('/data/ew_droplet/d2-a2/',
                             999, 50, True, False, 0.0186)
x.plot(time, midpoint, color='xkcd:azure')
grad = diff(midpoint) / diff(time)
del time[-1]
xx.plot(time, grad, color='xkcd:azure')

x.set_xlabel(r'$t$', fontsize = 16)
x.set_ylabel(r'$r$', fontsize = 16)
x.set_xticks(np.arange(0, max(time)+1, 2000.0))
x.set_xlim(min(time), max(time)+1)

xx.set_xticks(np.arange(0, max(time)+1, 2000.0))
xx.set_xlim(min(time), max(time)+1)
xx.set_xlim(0, max(time))
xx.set_ylim(-0.6, 0.6)
xx.set_xlabel(r'$t$', fontsize = 16)
xx.set_ylabel(r'$\dot{ r }$', fontsize =16)

aqua_patch = mpatches.Patch(color='xkcd:darkblue', label=
                            r'$\Delta a / a = 0.0067$')
azur_patch = mpatches.Patch(color='xkcd:azure', label=
                            r' $\Delta a / a = 0.0186$')

x.legend(handles=[aqua_patch, azur_patch],
           loc='upper right',
           fontsize=10)

f.suptitle(r'EW-droplet, BAG-model, $\alpha = 0.5$, $v_w = 0.44$, $R_b(0) = 4520$')
x.set_title(
    r'   $r(t)$, where $\phi(r) \approx \phi_b /2$, i.e. the location of the wall wrt time')
xx.set_title('The corresponding wall velocities')

mng = plt.get_current_fig_manager()
mng.full_screen_toggle()
#plt.show()
plt.savefig('plot_wall_fc.png', dpi = 400)
plt.show()

#---------------------------------------------------------------------

stop = thyme.time()
print('time', stop-start)

