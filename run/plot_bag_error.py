
import numpy as np
import pylab as pl
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib as mpl
import os
os.getcwd()
plt.style.use('classic')
owd = os.getcwd()

def plot_ve(m, k): 
    name1 = 'data-extracted.'
    label = '%05d' %m
    name2 = '.txt'
    filename = name1 + label + name2
    path1 = '/data/bag_tanh/alpha-0.003/eta-'
    path2 = k
    path3 = '/'
    pathname = path1 + path2 + path3
    fpath = os.getcwd() + pathname + filename
    f = open(fpath, 'r')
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

    return(xi, v, phi, T)

#---------------------------------------------------------------------

filename1 = 'data-extracted.00800.txt'
fpath = os.getcwd()+'/data/kurki-paper/eta-1.0/'+filename1
f = open(fpath, 'r')
data = f.readlines()
t = data[0]
n = len(data)-1
r = np.zeros(n)
vv = np.zeros(n)
phi = np.zeros(n)
T = np.zeros(n)
tt = np.zeros(n)
for i in range(n):
    tt[i] = t
for i in range(n):
    cols = data[i+1].split()
    r[i] = float(cols[0])
    vv[i] = float(cols[1])
    phi[i] = float(cols[2])
    T[i] = float(cols[3])
xxi = np.divide(r, tt)
f.close()
vh = vv

m = 100 - 1

#---------------------------------------------------------------------

k = '0.243'
(xi, v, phi, T) = plot_ve(m, k)
vb = v
y = np.zeros(n)
for i in range(n):
    y[i] = np.divide((vh[i]-vb[i]), vh[i])
pl.plot(xi, y, '-k')

k = '0.245'
(xi, v, phi, T) = plot_ve(m, k)
vb = v
y = np.zeros(n)
for i in range(n):
    y[i] = np.divide((vh[i]-vb[i]), vh[i])
pl.plot(xi, y, '-b')

k = '0.244'
(xi, v, phi, T) = plot_ve(m, k)
vb = v
y = np.zeros(n)
for i in range(n):
    y[i] = np.divide((vh[i]-vb[i]), vh[i])
pl.plot(xi, y, '-c')

k = '0.2'
(xi, v, phi, T) = plot_ve(m, k)
vb = v
y = np.zeros(n)
for i in range(n):
    y[i] = np.divide((vh[i]-vb[i]), vh[i])
pl.plot(xi, y, '-m')

k = '0.25'
(xi, v, phi, T) = plot_ve(m, k)
vb = v
y = np.zeros(n)
for i in range(n):
    y[i] = np.divide((vh[i]-vb[i]), vh[i])
pl.plot(xi, y, '-g')
'''
k = '1.0'
(xi, v, phi, T) = plot_ve(m, k)
vb = v
y = np.zeros(n)
for i in range(n):
    y[i] = np.divide(vh[i]-vb[i], vh[i])
pl.plot(xi, y, '-r')
'''

#---------------------------------------------------------------------

plt.plot((0, 1), (0, 0), '--k')
pl.xlim(0., 0.15)
#pl.ylim(0, 60)
pl.ylim(-80, 20)
pl.xlabel(r'$\xi$', fontsize = 16)
pl.ylabel(r'$\frac{v_{HT}-v_{B}}{v_{HT}}$', fontsize = 18)
#plt.title(r'Error between the models')
key_patch = mpatches.Patch(color='black', label=r'$\eta = 0.243$')
blue_patch = mpatches.Patch(color='blue', label=r'$\eta = 0.245$')
cyan_patch = mpatches.Patch(color='cyan', label=r'$\eta = 0.244$')
green_patch = mpatches.Patch(color='green', label=r'$\eta = 0.25$')
mag_patch = mpatches.Patch(color='magenta', label=r'$\eta = 0.2$')
plt.legend(handles=[ mag_patch, key_patch, cyan_patch, blue_patch, green_patch ], loc='lower left', fontsize=12)
plt.savefig('plot_velo_bubble_bag_error.png', dpi = 400)
plt.show()

