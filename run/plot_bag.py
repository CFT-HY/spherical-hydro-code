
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

def plot(m):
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
    f.close()

    return(r, v, phi, T)

    

m = 100
m = m-1
d = 10
#m = 18
#d = 1

# ordinary plots, with gradient

#pl.plot(xi, 0, '-k')
#plt.axes()

(r, v, phi, T) =  plot(0)
plt.plot(r, phi)
plt.xlabel(r'$r$', fontsize = 16)
plt.ylabel(r'$\phi$', fontsize =16)
plt.title(r'Initial scalar field')
plt.savefig('plot_field0_bubble_bag.png', dpi = 200)
plt.show()
(r, v, phi, T) =  plot(0)
plt.plot(r, v)
plt.xlabel(r'$r$', fontsize = 16)
plt.ylabel(r'$v$', fontsize =16)
plt.title(r'Initial fluid velocity configuration')
plt.savefig('plot_velo0_bubble_bag.png', dpi = 200)
plt.show()


num_plots = int(m/d) + 1
colormap = plt.cm.Blues
plt.gca().set_color_cycle([colormap(i) for i in np.linspace(0.2, 1., num_plots)])
i = 1
while (i <= m):
    #print(i)
    (xi, v, phi, T) = plot_v(i)
    plt.plot(xi, v)
    i += d
    if (i > m):
        break  
    #pl.xlim(0, 1.2)
    #pl.ylim(-0.0015, 0.0015)
    #plt.axhline(y = 0)
    #l = 100*i
    #label = '%05d' %l
    #plt.title('t = ' + label)
    #plt.xlabel(r'$\xi$', fontsize = 16)
    #plt.ylabel(r'$v$', fontsize =16)
    #figname = 'plot_velo_bubble_bag_'
    #ext = '.png'
    #plt.savefig(figname + label + ext, dpi = 1000)


pl.xlim(0, 1) #0.3)
#pl.ylim(-0.02, 0.04) #0.0015)
#plt.plot((0, 1), (0, 0), 'k-')
plt.xlabel(r'$\xi$', fontsize = 16)
plt.ylabel(r'$v$', fontsize =16)
plt.title(r'Fluid velocity evolution')
plt.savefig('plot_velo_bubble_bag.png', dpi=400)
plt.show()
sys.exit()
vb = v


plt.gca().set_color_cycle([colormap(i) for i in np.linspace(0.2, 1., num_plots)])

i = 1
while (i <= m):
    (xi, v, phi, T) = plot_v(i)
    plt.plot(xi, phi)
    i += d
    if (i > m):
        break
pl.xlim(0, 1) #0.1)
pl.ylim(0, 5) #2.2)
plt.xlabel(r'$\xi$', fontsize = 16)
plt.ylabel(r'$\phi$', fontsize =16)
plt.title('Field evolution')
plt.savefig('plot_field_bubble_bag.png', dpi = 200)
plt.show()

(xi, v, phi, T ) = plot_v(m)
plt.plot(xi, v)
plt.xlabel(r'$\xi$', fontsize = 16)
plt.ylabel(r'$v$', fontsize =16)
plt.title(r'Final fluid velocity configuration')
plt.savefig('plot_velom_bubble_bag.png', dpi = 200)
plt.show()

(xi, v, phi, T ) = plot_v(m)
plt.plot(xi, phi)
plt.xlabel(r'$\xi$', fontsize = 16)
plt.ylabel(r'$\phi$', fontsize =16)
plt.title(r'Final scalar field')
plt.savefig('plot_phim_bubble_bag.png', dpi = 200)
plt.show()


plt.gca().set_color_cycle([colormap(i) for i in np.linspace(0.2, 1., num_plots)])

i = 1
while (i <= m):
    (xi, v, phi, T) = plot_v(i)
    plt.plot(xi, T)
    i += d
    if (i > m):
        break
pl.xlim(0, 0.8)
#pl.ylim(0.8585, 0.8604)
#pl.xlim(0, 1) #0.10)
#pl.ylim(0.6, 0.65)
pl.ylim(0, 1)
plt.xlabel(r'$\xi$', fontsize = 16)
plt.ylabel(r'$T$', fontsize =16)
plt.title(r'Temperature evolution')
plt.savefig('plot_temp_bubble_bag.png', dpi = 200)
plt.show()

#-----------------------------------------------------------------------------


(xi, v, phi, T) = plot_v(m)

#end = 10000

# for plotting the etas

#for i in range(end):
    #print(v[i])
    #print(xi[i])

# for comparing the results

plt.plot(xi, v, '-c')
vmax = np.ndarray.max(v)
print('bag:', vmax)

filename0 = 'data-cf-2.txt'
os.chdir('/home/evilhone/evilhone/Luk/koodi/spherical-hydro-code/run')
fpath = os.getcwd()+'/data/kurki-paper/eta-1.0/'+filename0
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
pl.plot(xxi, vv, '-b')
vmax = np.ndarray.max(vv)
print('high-T:', vmax)
f.close()

os.chdir(owd)
#pl.xlim(0.5, 0.7)
#pl.ylim(0, 0.1)
pl.xlim(0, 1)#0.3)
pl.ylim(0, 0.0015)
plt.xlabel(r'$\xi$', fontsize = 16)
plt.ylabel(r'$v$', fontsize =16)
cyan_patch = mpatches.Patch(color='cyan', label=r'Bag, $\eta = 0.243$')
blue_patch = mpatches.Patch(color='blue', label=r'High-T, $\eta = 1.0$')
green_patch = mpatches.Patch(color='green', label=r'Paper')
plt.legend(handles=[cyan_patch, blue_patch, green_patch], loc='upper right', fontsize=12)
plt.title(r'Comparison of models')
plt.savefig('plot_velo_bubble_bag_cf.png', dpi=400)
plt.show()


vh = vv

y = np.zeros(n)
for i in range(n):
    y[i] = np.divide(abs(vh[i]-vb[i]), vh[i])
pl.plot(xi, y, '-k')
pl.xlabel(r'$\xi$', fontsize = 16)
pl.ylabel(r'$\frac{|v_{HT}-v_{B}|}{v_{HT}}$', fontsize = 18)
plt.title(r'Error between the models')
#key_patch = mpatches.Patch(color='k', label=r'$\eta = 0.243$')
#plt.legend(handles=[key_patch], loc='upper right', fontsize=12)
plt.savefig('plot_velo_bubble_bag_error.png', dpi = 400)
plt.show()
