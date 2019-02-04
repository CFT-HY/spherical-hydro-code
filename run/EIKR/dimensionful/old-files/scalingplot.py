#!/usr/bin/env python

import sys, os, time, string, array, pylab, textwrap, math
import matplotlib.pyplot as plt

files = ['data-extracted.00004.txt', 'data-extracted.00008.txt',
         'data-extracted.00012.txt', 'data-extracted.00016.txt',
         'data-extracted.00020.txt', 'data-extracted.00040.txt']
times = [500,1000,1500,2000,2500,5000]
phi0 = 2.02087

xmin = 0.3
xmax = 0.6
vmax = 0.02

x = []
vel = []
phi = []



# pylab 2x1 figure
fig = pylab.figure()
gs = pylab.GridSpec(2,1,height_ratios=[1,2])
ax1 = pylab.subplot(gs[0])

# Put time in title
# pylab.title(('t=%.1f $T_\mathrm{c}^{-1}$' % t),fontsize=15)
pylab.title('Weak parameters')


# vel plot:
ax2 = pylab.subplot(gs[1], sharex=ax1)



for i,(file,t) in enumerate(zip(files, times)):

    x = []
    vel = []
    phi = []

    for line in open(file):
        bits = string.split(line)
        x.append(float(bits[0]))
        vel.append(float(bits[1]))
        phi.append(float(bits[2]))


    curvespec = 'r'

    if i == (len(files)-1):
        curvespec = 'k'
    
    # phi/phi0 plot:
    ax1.plot([xcoord/t for xcoord in x],
             [ycoord/phi0 for ycoord in phi], curvespec)

    ax2.plot([xcoord/t for xcoord in x], vel, curvespec)


ax1.plot([0.44,0.44],[0,1.1],'k:')
ax2.plot([0.44,0.44],[0,vmax],'k:')

ax1.axis([xmin, xmax, 0, 1.1])
ax1.set_ylabel('$\phi/\phi_0$',fontsize=15)

pylab.setp(ax1.get_xticklabels(), visible=False)

ax2.axis([xmin, xmax, 0, vmax])
ax2.set_ylabel('$V$',fontsize=15)

# common x axis
xtickpos = [0.3, 0.4, 0.44, 0.5, 1.0/math.sqrt(3.0), 0.6]
xticklabels = ['0.3', '0.4', '$v_\mathrm{w} \approx 0.44$', '0.5', '$c_\mathrm{s}$', '0.6']

plt.xticks(xtickpos, xticklabels)
ax2.set_xlabel('$R/t$',fontsize=15)

# save plot
fig.savefig('plot.eps')
sys.stderr.write('Saved plot to: plot.eps\n')
pylab.close()

