
# Based on code provided by Clara Lage

import numpy as np
from scipy import signal


class MatchingPursuit():
    def __init__(self,kernel,y,dat = 0):
        self.y = y
        self.N = len(y)
        self.C = 1
        self.K = len(kernel)
        self.k = (len(kernel))/2
        self.size_d = len(kernel[0])
        
       
               
        #list of kernels
        self.kernel = [0]*self.K
        self.k_inv = [0]*self.K
       
        
        for k in range(len(kernel)):
            self.kernel[k] = kernel[k]
            self.l = len(self.kernel[0]) #all dictionaries have the same lenght
            self.k_inv[k] = np.array([self.kernel[k][-i] for i in range(len(self.kernel[k]))])
         
        #Dictionary infs:
        self.v = dat.velocity_direction_list #list of speeds
        self.size_p = dat.p*dat.delta_x #size of p in 100bp
        self.count_zeros = 10
        self.size_dic = dat.size_dic
        self.dic_size = dat.size_dic*dat.delta_x #size of dictionaries in 100bp        
    
    
 
    def MP(self,eps = 0,max_iter = 10,error = 0.8):
       alpha,y_approx,score = self.matchingpursuit_opt(8,eps,max_iter,error)
       return alpha,y_approx,score
   
   
    def matchingpursuit_opt(self,s_limit, eps,max_iter,error):
        alpha = np.zeros([self.K,self.N])
        score = np.zeros([self.K,self.N])
        speed = np.zeros([self.K,self.N])
        norm_dif = np.zeros([self.K,self.N])
        e = np.zeros(self.N)
        e = e + self.y
        iteration = 0
        max_error = 0
        y_approx = []
        f_value = []

        self.ALPHA = np.zeros([max_iter,self.K,self.N])
        previous_cor = np.ones([self.K, self.N])
        while iteration < max_iter:
  
     
            matrix_cor = np.zeros([self.K, self.N])
            matrix_e = np.zeros([self.K, self.N])
            error_cor = np.zeros([self.K, self.N])
            matrix_d = np.zeros([self.K,self.N])
         
            
            
            ones = np.ones(self.dic_size + self.count_zeros)
            ones_d = np.ones(len(self.y))
      
            norm_e = np.sqrt(signal.convolve(e**2,ones,mode = 'full'))
     
          
            for k in range(self.K):
     
    
                if k < 2*self.k:
                    
                    norm_d = np.sqrt(np.convolve(self.k_inv[k]**2,ones_d,mode = 'full'))
                    begin,end = self.cut_convolve_d(k)
                    matrix_d[k,:] = norm_d[begin:end]
   
                    begin,end = self.cut_convolve(k)
                    matrix_e[k,:] = norm_e[begin:-end]
                    
                    cor = signal.convolve(e, self.k_inv[k], mode='full')
                    begin,end = self.cut_convolve_d(k)
                    matrix_cor[k,:] = cor[begin:end]
                 
          
             
                for i in range(self.N):
                    
                    if matrix_e[k,i] >= 0.1:
                        error_cor[k,i] = matrix_cor[k,i]/(matrix_e[k,i]*matrix_d[k,i]) 
            
            max_error = error_cor.max()
            if max_error < error:
                break
            #score = score + [max_error]
            max_index = np.unravel_index(error_cor.argmax(), error_cor.shape)
            
            k_index = max_index[0]

           
            tau_index = max_index[1] 
       
            if previous_cor[k_index,tau_index] < error:
                break
            begin,end = self.out_of_zero(k_index,tau_index)
            y= np.zeros(self.N)
            y[begin:end] = self.y[begin:end]
            amplitude = np.dot(self.translation(k_index,tau_index),y)/np.linalg.norm(self.translation(k_index,tau_index))**2
            alpha[k_index,tau_index] = alpha[k_index,tau_index] + amplitude
            score[k_index,tau_index] = max_error
            ind = round(k_index%(2*self.k))
            speed[k_index,tau_index] = 1/self.v[ind]
            
           
            v = np.zeros(len(self.y))
            if k%2== 0 and k<2*self.k:
                v[begin:end ] = e[begin:end]
            elif k < 2*self.k:
                v[begin:end] = e[begin:end]
            else:
                v[begin:end] = e[begin:end]
            
            e  = e - v 
                
            self.ALPHA[iteration,k_index,tau_index] = amplitude
            iteration = iteration + 1
            obj,y_approx = self.obj_l2(alpha)
            #### Euclidian distance#####
            new_matrix  = np.zeros([self.K,self.N])
            new_matrix[k_index,tau_index] = amplitude
            obj_iter,y_approx_iter = self.obj_l2(new_matrix)
          

            f_value = f_value + [obj]
            
  
            previous_cor = error_cor
        return alpha,y_approx,score

    

#OBJ COMPUTATIONS
    
  
    def obj_l2(self,alpha):
        y_approx = np.zeros(self.N)
        for k in range(self.K):
            y_approx_k = signal.convolve(alpha[k,:],self.kernel[k], mode = 'full')
            begin,end = self.cut_convolve_approx(k)
            y_approx = y_approx + y_approx_k[begin:end]
        return (1/2)*np.sum((y_approx - self.y)**2),y_approx
    
  
    
#AUXILIAR FUNCTION MP

    def translation(self,k,tau):
         alpha = np.zeros([self.N])
         alpha[tau] = 1
         v = signal.convolve(alpha, self.kernel[k], mode='full')
         begin,end = self.cut_convolve_approx(k)
         v = v[begin:end]
         return v
    
    
    def out_of_zero(self,k,i):
        d_trans = self.translation(k,i)
        no_zeros = np.argwhere(d_trans > 1.e-6)
        begin = np.max([np.min(no_zeros),0])
        end = np.min([np.max(no_zeros), self.N]) + 1
        if k%2 == 0 and k < 2*self.k:
            begin = np.max([begin - self.count_zeros,0])
        elif k < 2*self.k:
            end = np.min([end + self.count_zeros,self.N])
        return begin,end
    
   

    
    def cut_convolve(self,k):
        if k < 2*self.k and k%2 == 0:
            begin = round(self.dic_size - (self.size_p*abs(self.v[k])))
            end = round(self.count_zeros + self.size_p*abs(self.v[k]) - 1)
        elif k < 2*self.k:
            begin = round(self.count_zeros + self.size_p*abs(self.v[k])) 
            end =  round(self.dic_size - self.size_p*abs(self.v[k]) - 1)
        return begin,end
            
            
    def cut_convolve_d(self,k):
           if k < 2*self.k and k%2 == 0:
               begin = round(self.dic_size - self.size_p*abs(self.v[k]))
               end = -round(self.size_p*abs(self.v[k]) -1)
           elif k < 2*self.k:
               begin = round(self.size_p*abs(self.v[k])) 
               end =  -round(self.dic_size - self.size_p*abs(self.v[k]) - 1)
           return begin,end
       
    def cut_convolve_approx(self,k):
           if k < 2*self.k and k%2 == 0:
                   begin = round(self.size_p*abs(self.v[k])) 
                   end =  -round(self.dic_size - self.size_p*abs(self.v[k]) - 1)
                   
           elif k < 2*self.k:
                   
                   begin = round(self.dic_size - self.size_p*abs(self.v[k]))
                   end = -round(self.size_p*abs(self.v[k]) -1)
           return begin,end
        