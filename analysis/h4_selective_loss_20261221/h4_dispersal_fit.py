import numpy as np

def scale(x):
 x=np.asarray(x,float);return (x-x.mean(0))/np.where(x.std(0)>1e-10,x.std(0),1)
def covars(z):
 return scale(z[['log_area','climate_pc1','climate_pc2','climate_pc3','climate_pc4']])
