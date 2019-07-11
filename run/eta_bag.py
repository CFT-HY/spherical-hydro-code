
import numpy as np
import pylab as pl
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib as mpl
plt.style.use('classic')

# 16 fig 3 equivalent

filename2 = 'eta_bag_log_v.txt' 
g = open(filename2, 'r')  
data2 = g.readlines()     
filename3 = 'eta_bag_log_xi.txt'
h = open(filename3, 'r')
data3 = h.readlines()

n = 13
m = 10000
v = np.zeros(m)           
x = np.zeros(m)

num_plots = n
colormap = plt.cm.Blues
plt.gca().set_color_cycle([colormap(i) for i in np.linspace(0.2, 1., num_plots)])
for i in range(n):       
    for j in range(m):    
        v[j] = data2[j+i*m]    
        x[j] = data3[j+i*m]    
    plt.plot(x, v)
pl.xlim(0, 1)

plt.text(0.8, 0.4, r'$\eta = 60$')
plt.text(0.1, 0.2, r'$\eta = 0.1$')
plt.savefig('plot_etas_bag.png')
plt.show()

g.close()
h.close()

