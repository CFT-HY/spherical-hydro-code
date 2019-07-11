
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
plt.style.use('classic')

eta_paper = np.array([0.34, 0.52, 0.66, 0.71, 0.81, 0.94, 1.2, 1.7, 3.5])
eta_run = np.array([0.33861, 0.68841,0.83681, 0.99175, 1.16354, 1.40381, 1.70323, #2.10869, 
			2.69950, 3.60966])
alph_paper = np.array([0.0050, 0.016, 0.050, 0.073, 0.11, 0.16, 0.23, 0.34, 0.50])
alph_run = np.array([0.005, 0.060, 0.115, 0.170, 0.225, 0.280, 0.335, #0.390, 
			0.445, 0.500])

plt.plot(eta_paper, alph_paper, '-b')
plt.plot(eta_run, alph_run, '-g')

eta_fill = np.interp(alph_run, alph_paper, eta_paper)
print(eta_fill)
x = eta_run - eta_fill
print(x)
y = alph_run
plt.plot(x, y, '-c')

blue_patch = mpatches.Patch(color='blue', label=
                            r'Paper')   
green_patch = mpatches.Patch(color='green', label=
                             r'Run')
cyan_patch = mpatches.Patch(color='cyan', label=r'The difference')
plt.legend(handles=[blue_patch, green_patch, cyan_patch],
           loc='lower right',
           fontsize=12)
plt.plot((0, max(eta_run)), (0, 0), '--k')
plt.plot((0, 0), (min(alph_run), max(alph_run)), '--k')
plt.ylim(min(alph_run), max(alph_run))
#plt.xlim(min(eta_run), max(eta_run))
plt.xlabel(r'$\eta$', fontsize = 16)
plt.ylabel(r'$\alpha_\theta$', fontsize =16)
plt.title(r'Comparison of scans')
plt.savefig('plot_eta_comp.png', dpi=400)
plt.show()



