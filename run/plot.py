#!/usr/bin/env python3
import numpy as np
import pylab as pl
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib as mpl
import sys
import os
os.getcwd()
#os.path.exists(direct)
plt.style.use('classic')
owd = os.getcwd()

def plot_v(m): 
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

    return(xi, v, phi, T)

m = 100
d = 10

num_plots = int(m/d) + 1
colormap = plt.cm.Blues
plt.gca().set_color_cycle([colormap(i) for i in np.linspace(0.2, 1., num_plots)])
    
#(r, xi, v, phi, T ) = plot_v(1)
#fig=plt.figure(figsize=(9,6))
#plt.plot(r, v)
#i = 0
#while (i < 10):
#    i += 1
#    (r, xi, v, phi, T) = plot_v(i)
#    plt.plot(r, v)
#plt.savefig('initial.png')
#plt.show()
i = 0
while (i < m):
    i += d
    (xi, v, phi, T) = plot_v(i)
    plt.plot(xi, v)
pl.xlim(0, 1) #0.3)
pl.ylim(0, 1) #0.0015)
plt.xlabel(r'$\xi$', fontsize = 16)
plt.ylabel(r'$v$', fontsize =16)
plt.savefig('plot_velo_bubble_bag.png', dpi=200)
plt.show()

plt.gca().set_color_cycle([colormap(i) for i in np.linspace(0.2, 1., num_plots)])

(xi, v, phi, T ) = plot_v(1)
plt.plot(xi, phi)
i = 0
while (i < m):
    i += d
    (xi, v, phi, T) = plot_v(i)
    plt.plot(xi, phi)
pl.xlim(0, 1) #0.1)
pl.ylim(0, 5) #2.2)
plt.xlabel(r'$\xi$', fontsize = 16)
plt.ylabel(r'$\phi$', fontsize =16)
plt.savefig('plot_field_bubble_bag.png', dpi = 200)
plt.show()

plt.gca().set_color_cycle([colormap(i) for i in np.linspace(0.2, 1., num_plots)])

(xi, v, phi, T ) = plot_v(1)
plt.plot(xi, T)
i = 0
while (i < m):
    i += d
    (xi, v, phi, T) = plot_v(i)
    plt.plot(xi, T)
pl.xlim(0, 0.8)
#pl.ylim(0.8585, 0.8604)
#pl.xlim(0, 1) #0.10)
pl.ylim(0.6, 0.65)
#pl.ylim(0, 1)
plt.xlabel(r'$\xi$', fontsize = 16)
plt.ylabel(r'$T$', fontsize =16)
plt.savefig('plot_temp_bubble_bag.png', dpi = 200)
plt.show()

#-----------------------------------------------------------------------------
sys.exit()
(xi, v, phi, T) = plot_v(m)
plt.plot(xi, v, '-c')
# fig 2 etc

#end = 10000

#for i in range(end):   # for eta.py and eta_wall.png
    #print(v[i])
    #print(xi[i])
vmax = np.ndarray.max(v)
print('bag:', vmax)
#index = np.where(v == vmax)
#print(xi[index])

# compare different models

#filename = '/evilhone/Luk/koodi/spherical-hydro-code/run/data/kurki-paper/eta-1.0/data-cf-2.txt'
filename0 = 'data-cf-2.txt'
os.chdir('/home/evilhone/evilhone/Luk/koodi/spherical-hydro-code/run')
fpath = os.getcwd()+'/data/kurki-paper/eta-1.0/'+filename0
#fpath = os.path.join(, filename0)
f = open(fpath, 'r')
data = f.readlines()
n = 241
x = np.zeros(n)
y = np.zeros(n)
for i in range(n):
    cols = data[i].split(', ')
    x[i] = float(cols[0])
    y[i] = float(cols[1])
plt.plot(x, y, '-g')
f.close()

filename1 = 'data-extracted.00800.txt'
fpath = os.getcwd()+'/data/kurki-paper/eta-1.0/'+filename1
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
pl.plot(xi, v, '-b')
vmax = np.ndarray.max(v)
print('eikr:', vmax)

os.chdir(owd)
#pl.xlim(0.5, 0.7)
#pl.ylim(0, 0.1)
pl.xlim(0, 0.3)
pl.ylim(0, 0.0015)
plt.xlabel(r'$\xi$', fontsize = 16)
plt.ylabel(r'$v$', fontsize =16)
cyan_patch = mpatches.Patch(color='cyan', label=r'BAG results')
blue_patch = mpatches.Patch(color='blue', label=r'EIKR results')
green_patch = mpatches.Patch(color='green', label=r'Paper results')
plt.legend(handles=[cyan_patch, blue_patch, green_patch], loc='upper right', fontsize=12)
plt.savefig('plot_velo_bubble_bag_cf.png', dpi=200)
plt.show()

f.close

