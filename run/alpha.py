import numpy as np

alphas = np.linspace(0.005, 0.5, 10)
#print len(alphas)
file = open('log_alphas.txt','w+')
for alpha in alphas:
    print alpha
    file.write('{0:.3f}\n'.format(alpha))
file.close()
