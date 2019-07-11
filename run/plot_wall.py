from __future__ import division
# for virtual terminal use:
import matplotlib
matplotlib.use('Agg')
import sys
import numpy as np
import pylab as pl
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.gridspec as gridspec
#sys.path.insert(0, "../../../home/evilhone/spherical-hydro-code/run/")
import hydro_eos as hye
import time as thyme
import os
from numpy import diff
from mpl_toolkits.axes_grid1 import make_axes_locatable
plt.style.use('classic')
owd = os.getcwd()

start = thyme.time()
m = 1999; d = 1
dabya=0.0059; path='droplet-dabya-0.0059-1-'; dphi=0.5; length=True
alph=[0.005, 0.060, 0.115, 0.170, 0.225, 0.280, 0.335, 0.390, 0.445, 0.500]
eta=[0.33861, 0.68841, 0.83681, 0.99175, 1.16354, 1.40381, 1.70323, 2.10869, 2.69950, 3.60966]
#dabya=0.5; path='droplet-dabya-0.5000-'; dphi=0.5; length=False
#alph=[0.280, 0.335, 0.390, 0.445, 0.500]; eta=[0.08849, 0.29591, 0.54984, 0.90774, 1.49281]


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

def get_curve(s, m, d, dabya):

    gstar = 106.75 #34.25
    gdeg = gstar*np.pi**2/90
    A = 0.5*(2./9.)
    l_w = 2.          # thin wall ansatz
    dgdeg = gdeg*dabya
    phi_b = 2*np.sqrt(6*dgdeg)/np.sqrt((3-np.sqrt(1-4*A)-12*A)/(
        (1-4*A)*l_w*l_w))
    lamb = (1+np.sqrt(1-4*A))*(1+np.sqrt(1-4*A))/(2*phi_b*phi_b*
                                                l_w*l_w*(1+np.sqrt(1-4*A)-4*A))
    alph = 2*phi_b*lamb/(1+np.sqrt(1-4*A))
    gamm = A*alph*alph/lamb
    x = hye.bag_model(gamm, alph, lamb, gdeg)
    #dphi = 0.5  # 0.05 # larger for larger dabya
    i = 1
    midpoint = []
    time = []
    while (i <= m):
        (t, r, xi, v, phi, T) = get_data(i, s)
        if (np.isnan(v[m]) == True):
            #print('skip0', i)
            i+= 1
            continue
        index = np.where((phi < phi_b/2 + dphi) &
                         (phi > phi_b/2 - dphi))[0]
        #print(t, r[index])
        if (len(index) == 0):
            #print('skip1', i)
            i += 1
            continue
        index = int((index[0]+index[-1])/2)
        print(t, i)
        midpoint.append(float(r[index]))
        time.append(float(t))
        i += d*1
        if (i >= m):
            if (len(time) == 0):
                print(s, time, midpoint)
            #if (r[index] == [] or t == []):
             #   print(s, 'not good')
            break
    '''
    (t, r, xi, v, phi, T) = get_data(m-1, s)
    index = np.where((phi < phi_b/2 + dphi) &
                     (phi > phi_b/2 - dphi))[0]
    index = int((index[0]+index[-1])/2)
    midpoint.append(float(r[index]))
    time.append(float(t))
    '''
    return time, midpoint

#--------------------------------------------------------------------

def spath(path, i):
    s = '/' + path + 'data/alph-%5.3f-BAG-dx-1.0/eta-%7.5f/' % (alph[i], eta[i])
    return s

#---------------------------------------------------------------------

#ax0 = plt.subplot2grid((1, 1), (0, 0))
#ax1 = plt.subplot2grid((3, 2), (1, 0))
#ax2 = plt.subplot2grid((1, 1), (0, 1))
#ax3 = plt.subplot2grid((3, 2), (1, 1))
#ax4 = plt.subplot2grid((2, 2), (1, 0))#(2, 0))
#ax5 = plt.subplot2grid((2, 2), (1, 1))#(2, 1))
f, (ax0, ax2) = plt.subplots(1, 2)
ax1 = ax0
ax3 = ax2
ax4 = ax0
ax5 = ax2
#'''
#s = '/droplet-dabya-%6.4f-data/alph-%5.3f-eta-%7.5f/' % (dabya, alph[0], eta[0])
s = spath(path, 0)
(time, midpoint) = get_curve(s, m, d, dabya)
#(t, r, xi, v, phi, T) = get_data(m, s) 
#print(time)
#print(midpoint)
#ax9.plot(time, phis, color='xkcd:cyan')
ax0.plot(time, midpoint, color='xkcd:cyan')
x = time
#print(x)
#print(time)
grad = diff(midpoint) / diff(time)
#print(len(grad))
del time[-1]
ax2.plot(time, grad, color='xkcd:cyan')

s = spath(path, 1)
(time, midpoint) = get_curve(s, m, d, dabya)
ax0.plot(time, midpoint, color='blue')
grad = diff(midpoint) / diff(time)
#print(time, midpoint)
del time[-1]
ax2.plot(time, grad, color='blue')

s = spath(path, 2)
(time, midpoint) = get_curve(s, m, d, dabya)
ax1.plot(time, midpoint, color='xkcd:fuchsia')
y = time
grad = diff(midpoint) / diff(time)
del time[-1]
ax3.plot(time, grad, color='xkcd:fuchsia')

s = spath(path, 3)
(time, midpoint) = get_curve(s, m, d, dabya)
ax1.plot(time, midpoint, color='xkcd:dark magenta')
grad = diff(midpoint) / diff(time)
del time[-1]
ax3.plot(time, grad, color='xkcd:dark magenta')

s = spath(path, 4)
(time, midpoint) = get_curve(s, m, d, dabya)
ax0.plot(time, midpoint, color='xkcd:darkgreen')
grad = diff(midpoint) / diff(time)
del time[-1]
ax2.plot(time, grad, color='xkcd:darkgreen')
#'''
if (length == True):
    #(time, midpoint) = get_curve('/data/kurki-paper/eta-1.0/',
    s = spath(path, 5)
    (time, midpoint) = get_curve(s, m, d, dabya)
    ax1.plot(time, midpoint, color='tab:blue')
    z = time
    grad = diff(midpoint) / diff(time)
    del time[-1]
    ax3.plot(time, grad, color='tab:blue')
    #(time, midpoint) = get_curve('/data/droplet/dabya-0.11/', 999, 50, True, True)
    #ax2.plot(time, midpoint, '-k')

    #(time, midpoint) = get_curve('/data/ew_droplet/alpha-0.5/dabya-0.0067/',
    #
    s = spath(path, 6)
    (time, midpoint) = get_curve(s, m, d, dabya)
    ax4.plot(time, midpoint, color='xkcd:aqua')
    grad = diff(midpoint) / diff(time)
    del time[-1]
    ax5.plot(time, grad, color='xkcd:aqua')

    #(time, midpoint) = get_curve('/data/ew_droplet/alpha-0.5/dabya-0.0186/',
    #
    s = spath(path, 7)
    (time, midpoint) = get_curve(s, m, d, dabya)
    ax4.plot(time, midpoint, color='xkcd:azure')
    grad = diff(midpoint) / diff(time)
    del time[-1]
    ax5.plot(time, grad, color='xkcd:azure')

    #(time, midpoint) = get_curve('/data/ew_droplet/alpha-0.05/dabya-0.0067/',
    s = spath(path, 8)
    (time, midpoint) = get_curve(s, m, d, dabya)
    ax4.plot(time, midpoint, color='xkcd:indigo')
    grad = diff(midpoint) / diff(time)
    del time[-1]
    ax5.plot(time, grad, color='xkcd:indigo')

    #(time, midpoint) = get_curve('/data/ew_droplet/alpha-0.05/dabya-0.0186/',
    #                            999, 50, True, False, 0.1)
    #s = '/droplet-dabya-%6.4f-data/alph-%5.3f-eta-%7.5f/' % (dabya, alph[9], eta[9])
    s = spath(path, 9)
    (time, midpoint) = get_curve(s, m, d, dabya)
    ax4.plot(time, midpoint, color='xkcd:violet')
    grad = diff(midpoint) / diff(time)
    del time[-1]
    ax5.plot(time, grad, color='xkcd:violet')
x = time
ax0.set_xlabel(r'$t$', fontsize = 16)
ax0.set_ylabel(r'$r$', fontsize =16)
ax0.set_xticks(np.arange(0, max(x)+1, round(max(x)/4., -3)))
ax0.set_xlim(min(x), max(x)+1)
#ax0.set_ylim(200, 1600)

ax2.set_xticks(np.arange(0, max(x)+1, round(max(x)/4., -3)))
ax2.set_xlim(min(x), max(x)+1)
ax2.set_xlim(min(x), max(x)-d)
ax2.set_xlim(0, 6000)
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
'''

###ax0.set_title(
   ### r'   $r(t)$, where $\phi(r) \approx \phi_b /2$', fontsize=10)
###ax2.set_title('The corresponding wall velocities', fontsize=10)
#ax4.set_title(
#    r'   $\eta = 3.5$, $\sigma \approx 21.6$, $R_c = 5480$, $L = 10 000$')

cyan_patch = mpatches.Patch(color='xkcd:cyan', label=
                            r'$\alpha = %5.3f$, $\eta = %7.5f$ ' % (alph[0], eta[0]))  # good
blue_patch = mpatches.Patch(color='blue', label=
                            r'$\alpha = %5.3f$, $\eta = %7.5f$ ' % (alph[1], eta[1]))
green_patch = mpatches.Patch(color='xkcd:darkgreen', label=
                             r'$\alpha = %5.3f$, $\eta = %7.5f$ ' % (alph[4], eta[4]))
                             #r'HT, droplet, $\alpha = 0.003$')
mag_patch = mpatches.Patch(color='magenta', label=
                           r'$\alpha = %5.3f$, $\eta = %7.5f$ ' % (alph[2], eta[2]))
                           #r'Bag, tanh-bubble, $\alpha = 0.003$')  # good
red_patch = mpatches.Patch(color='xkcd:dark magenta', label=
                           r'$\alpha = %5.3f$, $\eta = %7.5f$ ' % (alph[3], eta[3]))
                           #r'Bag, tanh-bubble, $\alpha = 0.5$')        # good
if (length == True):
    yel_patch = mpatches.Patch(color='tab:blue', label=
                                r'$\alpha = %5.3f$, $\eta = %7.5f$ ' % (alph[5], eta[5]))
    #r'HT, gaussian bubble, $\alpha = 0.003$')
    aqua_patch = mpatches.Patch(color='xkcd:aqua', label=
                                r'$\alpha = %5.3f$, $\eta = %7.5f$ ' % (alph[6], eta[6]))
                            #r'Bag EW, $\eta = 3.5$, $R_c = 7100$')
                            #r'Bag EW, $\alpha = 0.5$, $\Delta a / a = 0.0067$')
    azur_patch = mpatches.Patch(color='xkcd:azure', label=
                                r'$\alpha = %5.3f$, $\eta = %7.5f$ ' % (alph[7], eta[7]))
                            #r'Bag EW, $\eta = 3.5$, $R_c = 5480$')
                            #r'Bag EW, $\alpha = 0.5$, $\Delta a / a = 0.0186$')
    indi_patch = mpatches.Patch(color='xkcd:indigo', label=
                                r'$\alpha = %5.3f$, $\eta = %7.5f$ ' % (alph[8], eta[8]))
                            #r'Bag EW, $\eta = 3.5$, $R_c = 2100$')
                            #r'Bag EW, $\alpha = 0.05$, $\Delta a / a = 0.0067$')
    viol_patch = mpatches.Patch(color='xkcd:violet', label=
                                r'$\alpha = %5.3f$, $\eta = %7.5f$ ' % (alph[9], eta[9]))
                            #r'Bag EW, $\eta = 3.5$, $R_c = 480$')
                            #r'Bag EW, $\alpha = 0.05$, $\Delta a / a = 0.0186$')
                            #key_patch = mpatches.Patch(color='black', label=r'Bag, droplet, $\alpha = 0.5$, $\Delta a /a$ bigger')
    #'''                        
    ax0.legend(handles=[cyan_patch, blue_patch, mag_patch, red_patch, green_patch,
                        yel_patch, aqua_patch, azur_patch, indi_patch, viol_patch],
               loc='upper right',
               #bbox_to_anchor=(1.1, 1),
               fontsize=6)
    #'''
else:
    ax0.legend(handles=[cyan_patch, blue_patch, mag_patch, red_patch, green_patch],
               loc='lower left',
               fontsize=8)
'''
ax1.legend(handles=[mag_patch, red_patch, yel_patch],
           loc='upper left',
          # bbox_to_anchor=(1.05, 1.),
           fontsize=10)

ax4.legend(handles=[aqua_patch, azur_patch,
    indi_patch, viol_patch],
           loc='upper right',
           #bbox_to_anchor=(0.6, 1.1),
           fontsize=10)
'''
f.tight_layout()
#ax0.set_aspect('equal')
#ax2.set_aspect('equal')
#plt.setp([a.get_xticklabels() for a in f.axes[:-1]], visible=True)
###f.suptitle(r'$\Delta a / a = %6.4f$' % dabya, fontsize=10)
#mng = plt.get_current_fig_manager()
#mng.full_screen_toggle()
#plt.show()
plt.savefig('walls_%3.1f_e.png' % dabya, dpi = 400)
plt.show()

#---------------------------------------------------------------------

stop = thyme.time()
print('time', stop-start)
