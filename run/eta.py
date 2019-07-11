

import numpy as np
import pylab as pl
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib as mpl
plt.style.use('classic')

filename = 'eta_data_long.txt'
#filename = 'eeta_data.txt'
f = open(filename, 'r')
data = f.readlines()

filename2 = 'eta_log_v.txt' #
g = open(filename2, 'r')  #
data2 = g.readlines()     #
filename3 = 'eta_log_xi.txt'
h = open(filename3, 'r')
data3 = h.readlines()

n = 4
#n = 7
#n = 30
m = 10000                   #
eta = np.zeros(n)
vmax = np.zeros(n)
xi = np.zeros(n)
v = np.zeros(m)           #
x = np.zeros(m)
    
for i in range(n):
    cols = data[i+1].split()
    eta[i] = float(cols[0])
    vmax[i] = float(cols[1])
    xi[i] = float(cols[2])

num_plots = n
colormap = plt.cm.Blues
plt.gca().set_color_cycle([colormap(i) for i in np.linspace(0.2, 1., num_plots)])
for i in range(n):        #
    for j in range(m):    #
        v[j] = data2[j+i*m]    #
        x[j] = data3[j+i*m]    #
    plt.plot(x, v)
pl.xlim(0, 1)
plt.text(0.09, 0.005, r'$\eta = 1.0$')
plt.text(0.4, 0.04, r'$\eta = 0.14$')
plt.text(0.6, 0.07, r'$\eta = 0.12$')
plt.text(0.7, 0.02, r'$\eta = 0.11$')
plt.savefig('plot_etas.png')
plt.show()

g.close()
h.close()
# fig 2 equivalent

#----------------------------------------------------------

# discontinuities etc

# to prdouce not-long-plot
#ffilename = 'eeta_data.txt'
#ff = open(ffilename, 'r')
#ddata = ff.readlines()
#n = 30                  
#eta = np.zeros(n)
#vmax = np.zeros(n)
#xi = np.zeros(n)
#v = np.zeros(m)           
#x = np.zeros(m)
#for i in range(n):
#    cols = ddata[i+1].split()
#    eta[i] = float(cols[0])
#    vmax[i] = float(cols[1])
#    xi[i] = float(cols[2])

n = 7

eta = np.zeros(n)
vmax = np.zeros(n)
xi = np.zeros(n)
v = np.zeros(m)           #
x = np.zeros(m)
    
for i in range(n):
    cols = data[i+1].split()
    eta[i] = float(cols[0])
    vmax[i] = float(cols[1])
    xi[i] = float(cols[2])

y = np.amax(vmax)              # value and location of the peak
y_index = np.where(vmax == y)
#print(y_index)
x = eta[y_index]
#x = eta.y_index
x = str(x)
y = round(y, 4)
y = str(y)

pl.plot(eta, vmax, '-b')
pl.xlim(0, 1)
plt.xlabel(r'$\eta$', fontsize = 16)
plt.ylabel(r'$v_{max}$', fontsize = 16)
plt.text(0.3, 0.06, r'At the peak $\eta$ = %s and $v_{max}$ = %s.' % (x, y))
plt.savefig('plot_eta_long.png')
###plt.savefig('plot_eta.png')
plt.show()


x = xi[y_index]
x = str(x)

pl.plot(xi, vmax, '-g')
plt.xlabel(r'$\xi \; (wall \; velocity)$', fontsize = 16)
plt.ylabel(r'$v_{max}$', fontsize = 16)
plt.text(0.01, 0.03, r'At the peak $\xi$ = %s and                      $v_{max}$ = %s.' % (x, y))
plt.savefig('plot_wall_velocity_long.png')
#plt.savefig('plot_eta.png')
plt.show()

plt.semilogx(eta, xi, 'ob')
plt.semilogx(eta, xi, '-k')
#pl.xlim(0, 2)
plt.xlabel(r'$\eta$', fontsize = 16)
plt.ylabel(r'$\xi \; (wall \; velocity)$', fontsize = 16)
plt.text(0.13, 0.6, r'$Discontinuity$')
plt.savefig('plot_eta_wall_long.png')
#plt.savefig('plot_eta_wall.png')   #dis!
plt.show()

f.close()
