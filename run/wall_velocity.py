from __future__ import division
# for virtual terminal use:
import matplotlib
matplotlib.use('Agg')
import sys
import numpy as np
import pylab as pl
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import hydro_eos as hye
import time
import os
#sys.path.insert(0, '../../../home/evilhone/spherical-hydro-code/run/')
#import findvmax as fvmax
plt.style.use('classic')
##mpl.style.use('seaborn')
owd = os.getcwd()
#print(owd)
#start = time.time()

#---------------------------------------------------------------------

#def goto(linenum):
 #   global line
  #  line = linenum

#class label(Exception): pass

# get the extracted data from the current folder
# n.b. m != 0

def get_data(path, alph, eta, m):
    
    name0 = path + 'data/alph-'
    labe0 = '%5.3f' %alph
    name1 = '-BAG-dx-1.0/eta-'
    labe1 = '%4.2f' %eta
    name2 = '/data-extracted.'
    labe2 = '%05d'%m
    name3 = '.txt'
    filename = name0 + labe0 + name1 + labe1 + name2 + labe2 + name3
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

m = 99
path = 'c'  # dabya = 0.0059
#path = 'd' # dabya = 0.5

os.chdir('../../../home/evilhone/spherical-hydro-code/run')
f = os.getcwd() + '/log_etas.txt' 
g = open(f, 'r')  
eta_data = g.readlines()[1:] # skips first line, anyway useless :/
n = len(eta_data)#-1
g.close()
f = os.getcwd() + '/log_alphas.txt'
g = open(f, 'r')
alph_data = g.readlines()
k = len(alph_data)#-1
g.close()
os.chdir(owd)

eta = np.zeros(n)
alph = np.zeros(k)
x = []
y = []
yx = []
labels = []
#handles = []
#i = 0
#j = 0
#while (i <= k):
for i in range(k):
    for j in range(n):
#    while (j <= n):
        alph[i] = float(alph_data[i])
        eta[j] = float(eta_data[j]) 
        (t, r, xi, v, phi, T) = get_data(path, alph[i], eta[j], m)
        vmax = np.ndarray.max(v)
        if (np.isnan(vmax) == False):
            #vmax = vmax[~np.isnan(vmax)]       # exception handling
            #[x for x in vmax if x]
            #print(alph[i], eta[j], vmax)
            index = np.where(v == vmax)
            index = list(list(zip(*index))[0]) 
            v_w = xi[index]
            #print(alph[i], eta[j], v_w)
            #if (abs(v_w) >= 0.1):              # remove anomalies from interpolation
                #if eta[i] not in x:
            x.append(eta[j])
            y.append((-1.)*round(float(v_w), 5))
            yx.append(round(float(v_w), 5))
    #print(x)
    #print(yx)
    colour = 'C%d' %i
    #handles.append(colour)
    plt.semilogx(x, yx, marker='.')
    ##p = np.polyfit(x, np.log(yx), 9)
    plt.semilogx(x, yx, color=colour)
    #plt.draw()
    #plt.pause(0.01)
    #plt.semilogx((x[0], x[-1]), (0.44, 0.44), '--k')
    goldi = np.interp(-0.44, y, x)
    print(' & %5.3f & %7.5f \\' % (alph[i], goldi))              # with latex tabular formatting
    plt.semilogx((goldi, goldi), (0, 0.5), '--k')
    #plt.xlabel(r'$\eta$')
    #plt.ylabel(r'$\xi$ at the wall')
    #plt.title(r'$\eta$ when $v_w = 0.44$')
    label = r'$\alpha = %5.3f$, $\eta = %7.5f$ ' % (alph[i], goldi)
    labels.append(mpatches.Patch(color=colour, label=label))
    #plt.savefig('wall_%s_%5.3f.png' % (path, alph[i]))
    #if (i < k):
    xa = x
    x = []
    y = []
    yx = []
plt.semilogx((xa[0], xa[-1]), (0.44, 0.44), '--k')
plt.legend(handles=labels, loc=3, fontsize=10)
plt.xlabel(r'$\eta$')                                                                                                                                                                  
plt.ylabel(r'$\xi$ at the wall')                                                                                                 
plt.title(r'$\eta$ when $v_w = 0.44$, $\Delta a / a = 0.0059$') 
plt.savefig('wall_%s.png' % path)
plt.close()
 #   i += 1
#(t, r, xi, v, phi, T) = get_data(0.01, 50)
#plt.plot(xi, v)
#plt.savefig('baa.png')
