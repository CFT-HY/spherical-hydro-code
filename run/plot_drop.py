import numpy as np
import pylab as pl
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib as mpl
import os
os.getcwd()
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
i = 0
while (i < m):
    i += d
    (xi, v, phi, T) = plot_v(i)
    plt.plot(xi, v)

pl.xlim(0, 1) #0.3)
pl.ylim(0, 0.5) #0.0015)
#plt.plot((0, 1), (0, 0), 'k-')
plt.xlabel(r'$\xi$', fontsize = 16)
plt.ylabel(r'$v$', fontsize =16)
plt.savefig('plot_velo_drop_bag.png', dpi=400)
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
plt.savefig('plot_field_drop_bag.png', dpi = 200)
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
pl.ylim(0, 1)
plt.xlabel(r'$\xi$', fontsize = 16)
plt.ylabel(r'$T$', fontsize =16)
plt.savefig('plot_temp_drop_bag.png', dpi = 200)
plt.show()
