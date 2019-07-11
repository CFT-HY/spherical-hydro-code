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
alph=[0.500]
eta=[3.60966]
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
    phis = []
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
        phis.append(float(phi[index]))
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
    return phis, time, midpoint

#--------------------------------------------------------------------

def spath(path, i):
    s = '/' + path + 'data/alph-%5.3f-BAG-dx-1.0/eta-%7.5f/' % (alph[i], eta[i])
    return s

#---------------------------------------------------------------------

ax0 = plt.subplot2grid((2, 2), (0, 0), rowspan=1, colspan=1)
#ax1 = plt.subplot2grid((3, 2), (1, 0))
ax2 = plt.subplot2grid((2, 2), (0, 1), rowspan=1, colspan=1)
#ax3 = plt.subplot2grid((3, 2), (1, 1))
#ax4 = plt.subplot2grid((2, 2), (1, 0))#(2, 0))
#ax5 = plt.subplot2grid((2, 2), (1, 1))#(2, 1))
#f, (ax0, ax2, ax9) = plt.subplots(2, 2)
ax9 = plt.subplot2grid((2, 2), (1, 0), rowspan=1, colspan=2)
ax1 = ax0
ax3 = ax2
ax4 = ax0
ax5 = ax2

s = spath(path, 0)
a = 1
c = 'xkcd:violet'
(phis, time, midpoint) = get_curve(s, m, d, dabya)
ax9.plot(time, phis, color=c, alpha=a)
ax4.plot(time, midpoint, color=c, alpha=a)
grad = diff(midpoint) / diff(time)
del time[-1]
ax5.plot(time, grad, color=c, alpha=a)

x = time
'''
dphi = 0.1
c = 'xkcd:indigo'
(phis, time, midpoint) = get_curve(s, m, d, dabya)
ax9.plot(time, phis, color=c, alpha=a)
ax4.plot(time, midpoint, color=c, alpha=a)
grad = diff(midpoint) / diff(time)
del time[-1]
ax5.plot(time, grad, color=c, alpha=a)
'''
dphi = 0.05
c = 'xkcd:azure'
(phis, time, midpoint) = get_curve(s, m, d, dabya)
ax9.plot(time, phis, color=c, alpha=a)
ax4.plot(time, midpoint, color=c, alpha=a)
grad = diff(midpoint) / diff(time)
del time[-1]
ax5.plot(time, grad, color=c, alpha=a)

dphi = 0.01
c = 'xkcd:aqua'
(phis, time, midpoint) = get_curve(s, m, d, dabya)
ax9.plot(time, phis, color=c, alpha=a)
ax4.plot(time, midpoint, color=c, alpha=a)
grad = diff(midpoint) / diff(time)
del time[-1]
ax5.plot(time, grad, color=c, alpha=a)

dphi = 0.1
c = 'xkcd:darkgreen'
(phis, time, midpoint) = get_curve(s, m, d, dabya)
ax9.plot(time, phis, color=c, alpha=a)
ax4.plot(time, midpoint, color=c, alpha=a)
grad = diff(midpoint) / diff(time)
del time[-1]
ax5.plot(time, grad, color=c, alpha=a)
'''
dphi = 0.01
c = 'tab:blue'
(phis, time, midpoint) = get_curve(s, m, d, dabya)
ax9.plot(time, phis, color=c, alpha=a)
ax4.plot(time, midpoint, color=c, alpha=a)
grad = diff(midpoint) / diff(time)
del time[-1]
ax5.plot(time, grad, color=c, alpha=a)
'''
dphi = 1.0
c = 'cyan'
(phis, time, midpoint) = get_curve(s, m, d, dabya)
ax9.plot(time, phis, color=c, alpha=a)
ax4.plot(time, midpoint, color=c, alpha=a)
grad = diff(midpoint) / diff(time)
del time[-1]
ax5.plot(time, grad, color=c, alpha=a)

dphi = 0.9
c = 'blue'
(phis, time, midpoint) = get_curve(s, m, d, dabya)
ax9.plot(time, phis, color=c, alpha=a)
ax4.plot(time, midpoint, color=c, alpha=a)
grad = diff(midpoint) / diff(time)
del time[-1]
ax5.plot(time, grad, color=c, alpha=a)

dphi = 2.04
c = 'xkcd:magenta'
(phis, time, midpoint) = get_curve(s, m, d, dabya)
ax9.plot(time, phis, color=c, alpha=a)
ax4.plot(time, midpoint, color=c, alpha=a)
grad = diff(midpoint) / diff(time)
del time[-1]
ax5.plot(time, grad, color=c, alpha=a)

dphi = 1.5
c = 'magenta'
(phis, time, midpoint) = get_curve(s, m, d, dabya)
ax9.plot(time, phis, color=c, alpha=a)
ax4.plot(time, midpoint, color=c, alpha=a)
grad = diff(midpoint) / diff(time)
del time[-1]
ax5.plot(time, grad, color=c, alpha=a)

ax0.set_xlabel(r'$t$', fontsize = 16)
ax0.set_ylabel(r'$r$', fontsize =16)
ax0.set_xticks(np.arange(0, max(x)+1, round(max(x)/4., -3)))
ax0.set_xlim(min(x), max(x)+1)
#ax0.set_ylim(200, 1600)

ax2.set_xticks(np.arange(0, max(x)+1, round(max(x)/4., -3)))
#ax2.set_xlim(min(x), max(x)+1)
ax2.set_xlim(min(x), max(x)-d)
#ax2.set_ylim(-0.6, 0.6)
ax2.set_xlabel(r'$t$', fontsize = 16)
ax2.set_ylabel(r'$\dot{ r }$', fontsize =16)

ax9.set_xticks(np.arange(0, max(x)+1, round(max(x)/4., -3)))
ax9.set_xlim(min(x), max(x)+1)
#ax9.set_xlim(min(x), max(x)-d)
#ax2.set_ylim(-0.6, 0.6)
ax9.set_xlabel(r'$t$', fontsize = 16)
ax9.set_ylabel(r'$\phi$', fontsize =16)


cyan_patch = mpatches.Patch(color='xkcd:cyan', label=
                            r'$d\phi = 1.0$')
                            #r'$\alpha = %5.3f$, $\eta = %7.5f$ ' % (alph[0], eta[0]))  # good
blue_patch = mpatches.Patch(color='blue', label=
                            r'$d\phi = 0.9$')
                            #r'$\alpha = %5.3f$, $\eta = %7.5f$ ' % (alph[1], eta[1]))
green_patch = mpatches.Patch(color='xkcd:darkgreen', label=
                             r'$d\phi = 0.1$')
                             #r'$\alpha = %5.3f$, $\eta = %7.5f$ ' % (alph[4], eta[4]))
                             #r'HT, droplet, $\alpha = 0.003$')
mag_patch = mpatches.Patch(color='magenta', label=
                           r'$d\phi = 1.5$')
                           #r'$\alpha = %5.3f$, $\eta = %7.5f$ ' % (alph[2], eta[2]))
                           #r'Bag, tanh-bubble, $\alpha = 0.003$')  # good
red_patch = mpatches.Patch(color='xkcd:dark magenta', label=
                           r'$d\phi = 2.0$')
                           #r'$\alpha = %5.3f$, $\eta = %7.5f$ ' % (alph[3], eta[3]))
                           #r'Bag, tanh-bubble, $\alpha = 0.5$')        # good
if (length == True):
    yel_patch = mpatches.Patch(color='tab:blue', label=
                               r'$d\phi = 0.01$') 
                               #r'$\alpha = %5.3f$, $\eta = %7.5f$ ' % (alph[5], eta[5]))
    #r'HT, gaussian bubble, $\alpha = 0.003$')
    aqua_patch = mpatches.Patch(color='xkcd:aqua', label=
                                r'$d\phi = 0.01$')
                                #r'$\alpha = %5.3f$, $\eta = %7.5f$ ' % (alph[6], eta[6]))
                            #r'Bag EW, $\eta = 3.5$, $R_c = 7100$')
                            #r'Bag EW, $\alpha = 0.5$, $\Delta a / a = 0.0067$')
    azur_patch = mpatches.Patch(color='xkcd:azure', label=
                                r'$d\phi = 0.05$')
                            #r'Bag EW, $\eta = 3.5$, $R_c = 5480$')
                            #r'Bag EW, $\alpha = 0.5$, $\Delta a / a = 0.0186$')
    indi_patch = mpatches.Patch(color='xkcd:indigo', label=
                                r'$d\phi = 0.1$')
                            #r'Bag EW, $\eta = 3.5$, $R_c = 2100$')
                            #r'Bag EW, $\alpha = 0.05$, $\Delta a / a = 0.0067$')
    viol_patch = mpatches.Patch(color='xkcd:violet', label=
                                r'$d\phi = 0.5$')
                            #r'Bag EW, $\eta = 3.5$, $R_c = 480$')
                              #r'Bag EW, $\alpha = 0.05$, $\Delta a / a = 0.0186$')
                            #key_patch = mpatches.Patch(color='black', label=r'Bag, droplet, $\alpha = 0.5$, $\Delta a /a$ bigger')
    #'''                        
    ax0.legend(handles=[mag_patch, cyan_patch, blue_patch, viol_patch, 
                        green_patch, azur_patch, aqua_patch],
               loc='upper right',
               #bbox_to_anchor=(1.1, 1),
               fontsize=6)
    #'''
else:
    ax0.legend(handles=[cyan_patch, blue_patch, mag_patch, red_patch, green_patch],
               loc='upper right',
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
##f.tight_layout()
#ax0.set_aspect('equal')
#ax2.set_aspect('equal')
#plt.setp([a.get_xticklabels() for a in f.axes[:-1]], visible=True)
###f.suptitle(r'$\Delta a / a = %6.4f$' % dabya, fontsize=10)
#mng = plt.get_current_fig_manager()
#mng.full_screen_toggle()
#plt.show()
plt.tight_layout()
plt.savefig('walls_%3.1f_a.png' % dabya, dpi = 200)
plt.show()

#---------------------------------------------------------------------

ax0 = plt.subplot2grid((2, 2), (0, 0), rowspan=1, colspan=1)
#ax1 = plt.subplot2grid((3, 2), (1, 0))
ax2 = plt.subplot2grid((2, 2), (0, 1), rowspan=1, colspan=1)
#ax3 = plt.subplot2grid((3, 2), (1, 1))
#ax4 = plt.subplot2grid((2, 2), (1, 0))#(2, 0))
#ax5 = plt.subplot2grid((2, 2), (1, 1))#(2, 1))
#f, (ax0, ax2, ax9) = plt.subplots(2, 2)
ax9 = plt.subplot2grid((2, 2), (1, 0), rowspan=1, colspan=2)
ax1 = ax0
ax3 = ax2
ax4 = ax0
ax5 = ax2

s = spath(path, 0)
a = 1
dphi = 0.01
c = 'xkcd:aqua'
(phis, time, midpoint) = get_curve(s, m, d, dabya)
ax9.plot(time, phis, color=c, alpha=a)
ax4.plot(time, midpoint, color=c, alpha=a)
grad = diff(midpoint) / diff(time)
del time[-1]
ax5.plot(time, grad, color=c, alpha=a)

dphi = 0.005
c = 'xkcd:darkgreen'
(phis, time, midpoint) = get_curve(s, m, d, dabya)
ax9.plot(time, phis, color=c, alpha=a)
ax4.plot(time, midpoint, color=c, alpha=a)
grad = diff(midpoint) / diff(time)
del time[-1]
ax5.plot(time, grad, color=c, alpha=a)

aqua_patch = mpatches.Patch(color='xkcd:aqua', label=
                                r'$d\phi = 0.01$')
green_patch = mpatches.Patch(color='xkcd:darkgreen', label=
                             r'$d\phi = 0.005$')
ax0.legend(handles=[aqua_patch, green_patch],
               loc='upper right',
               fontsize=8)

ax0.set_xlabel(r'$t$', fontsize = 16)
ax0.set_ylabel(r'$r$', fontsize =16)
ax0.set_xticks(np.arange(0, max(x)+1, round(max(x)/4., -3)))
ax0.set_xlim(min(x), max(x)+1)
#ax0.set_ylim(200, 1600)

ax2.set_xticks(np.arange(0, max(x)+1, round(max(x)/4., -3)))
#ax2.set_xlim(min(x), max(x)+1)
ax2.set_xlim(min(x), max(x)-d)
#ax2.set_ylim(-0.6, 0.6)
ax2.set_xlabel(r'$t$', fontsize = 16)
ax2.set_ylabel(r'$\dot{ r }$', fontsize =16)

ax9.set_xticks(np.arange(0, max(x)+1, round(max(x)/4., -3)))
ax9.set_xlim(min(x), max(x)+1)
#ax9.set_xlim(min(x), max(x)-d)
#ax2.set_ylim(-0.6, 0.6)
ax9.set_xlabel(r'$t$', fontsize = 16)
ax9.set_ylabel(r'$\phi$', fontsize =16)

plt.tight_layout()
plt.savefig('walls_%3.1f_b.png' % dabya, dpi = 200)
plt.show()
    

#-------------------------------------------------------------------------------

stop = thyme.time()
print('time', stop-start)
