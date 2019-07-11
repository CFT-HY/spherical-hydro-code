import numpy as np

etas=np.logspace(np.log10(0.01),np.log10(10.),num=30)
print len(etas)
file = open('log_etas.txt','w+')
for eta in etas:
    print eta
    file.write('{0:.2f}\n'.format(eta))
file.close()
