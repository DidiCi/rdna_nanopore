# Based on code provided by Clara Lage

import numpy as np
from random import gauss
from numpy import array
import random
from scipy.fft import fft, ifft
from scipy import signal 



class DictionaryData():
    def __init__(self, K, tau1 = 0.79,tau2 = 2, a = 0.05, size_dic = 20, h = 0.4, vlim = [0.5,3]):
        #curve parameters
        self.tau1 = tau1
        self.tau2 = tau2
        self.p = 2
        self.a = a
        self.h = h
        self.size_dic = size_dic 
       
     
        self.delta_x = 10 #data points by kb
     
        self.K = K


        #lists dictionaries
        v_min = vlim[0]
        v_max = vlim[1]

        self.velocity = [v for v in np.arange(v_min,v_max,(v_max - v_min)/self.K)]

        self.velocity_list = [v for v in self.velocity] 
        self.velocity_direction_list = [((-1)**n)*v for v in self.velocity_list for n in [0,1] ]


        
    
        
    
          
    def time_curve(self,t,h):
      if 0 <= t < self.p:
          f = self.h*(1 - np.exp(-t/self.tau1))
      elif t >= self.p:
          f = self.h*(1 - np.exp(-self.p/self.tau1)) + (self.a - self.h*(1 - np.exp(-self.p/self.tau1)))*(1 - np.exp(-(t-self.p)/self.tau2))
      else:
         f = 0
      return f
  
    def time_centered_curve(self,t,h):
        return self.time_curve(t + self.p,h)
        
    def x_curve(self,x,v,h,x0):
        t_pos = (x - x0)*v 
        f = self.time_centered_curve(t_pos,h)
        return f
           
        
    def GenerateConvDictionary(self):
     d_list = []
     d_data = np.zeros([len(self.velocity),2,self.delta_x*2*self.size_dic + 1])
     born = self.p*np.max(self.velocity)
     for v in self.velocity:
         d1 =np.array([self.x_curve(t,1/v,self.h,0) for t in np.arange(-self.p*v,self.size_dic - self.p*v ,1/self.delta_x)])
         d2 = np.flip(d1)
         #d2 =np.array([self.x_curve(t,-1/v,self.h,0) for t in np.arange(-self.size_dic + self.p*v , self.p*v + 1/self.delta_x,1/self.delta_x)])
         d_list = d_list + [d1] + [d2]
     return d_list
 
    def Gendata(self,size):
        d = self.GenerateConvDictionary()
        alpha = np.zeros(size)
        loc = random.randint(0,size)
        alpha[loc] = 1
        dic = random.randint(0,2*self.K)
        sim_signal = signal.convolve(alpha, d[dic], mode='same')
        return sim_signal,int(np.argmax(d[dic]) + loc - len(d[dic])/2) + 1
        
 
   
  