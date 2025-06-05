import os
import numpy as np
from scipy.optimize import minimize
import time
from collections import Counter
import sys
import array
import math
import matplotlib.pyplot as plt

#notice this is a python3.0 script
def main():

  #================================================================================
  #STEP 1: 
  # Read all fort.30 in each subfolder k with initial conditions of c,v,j,b,s
  # Combined all fort.30 into one list called combined_fort, one file called combined_fort.txt
  # In array combined_fort, there often exist more trajectories than needed, for example, 
  #   we need 10000 trajectories, but often we ran 11000 trajectories in case some of those 
  #   are bad. 
  # Clean the combined_fort list, to make sure we have, say, 10000 good trajectories 
  #   the final cleaned list is called final_list
  # The final_list is analyzed. Therefore, three output files are generated: 
  #   1. method.dat, for example, CSDM.dat or kCSDM6.dat, which involves all trajectories
  #   2. method_nd.dat, for example, CSDM_nd.dat or kCSDM6_nd.dat, which involves non-dissociated trajectories
  #     with products are in the form of, for example, O+O2
  #   3. method_d.dat, for example, CSDM_d.dat or kCSDM_d.dat, which involves dissociated trajectories 
  #     with products are in the form of, for example, O+O+O
  # In each of analyzed file, CSDM.dat or kCSDM6.dat, the following information is saved: 
  #   initial condition: c,v,j,b,s; and statistics of the ensemble, for example, 10000 trajectories. 
  # The current implementation invovles statistics of # of trajectories in: each final arrangement, 
  #   each final electronic state, each final vibrational state, each final rotational state.



  #arrangement, arrange[0]=AB+C, arrange[1]=BC+A, arrange[2]=CA+B, arrange[3]=A+B+C
  arrange=np.zeros((4),dtype=int)
  #electronic state
  electronic_state=np.zeros((6),dtype=int)
  #diatomic vibrational state
  vibrational_state=np.zeros((10000),dtype=float) 
  #diatomic rotational state 
  rotational_state=np.zeros((10000),dtype=float)

  #arrangement, arrange[0]=AB+C, arrange[1]=BC+A, arrange[2]=CA+B, arrange[3]=A+B+C
  arrange_d=np.zeros((4),dtype=int)
  arrange_nd=np.zeros((4),dtype=int)
  #electronic state
  electronic_state_d=np.zeros((6),dtype=int)
  electronic_state_nd=np.zeros((6),dtype=int)
  #diatomic vibrational state
  vibrational_state_d=np.zeros((10000),dtype=float)
  vibrational_state_nd=np.zeros((10000),dtype=float)
  #diatomic rotational state 
  rotational_state_d=np.zeros((10000),dtype=float)
  rotational_state_nd=np.zeros((10000),dtype=float)

  for i in 'CSDM','kCSDM6','kCSDM7':
    filename=i+'.dat'
    file0=open(filename,'w')
    # c: collision energy; v: vibrational level; j: rotational level
    # b: impact parameter; s: electronic state
    # k: parallelized subfolders for each c,v,j,b,s initial condition
    for c in 4.0,4.5,5.0,5.5,6.0,6.5,7.0: 
      for v in 0,5,10,15,20: 
        for j in 1,7,13,19: 
          for b in 1,2,3,4,5: 
            for s in 1,2: 
              #first, clean data
              filelist={}
              index=0
              for k in range(1,40):
                #!!!!!!Change the folder where the calculations are done.
                directory="/FOLDER_RUNNING_EXAMPLE/"+str(i)+"/collision_"+str(c)+"/vibration_"+str(v)+"/rotation_"+str(j)+"/impact_parameter_"+str(b)+"/electronic_state_"+str(s)+"/"+str(k)
                fort30=directory+"/fort.30"            
                if os.path.exists(fort30):
                  filelist[index]=fort30
                  index=index+1
              #!!!!!!Change the folder where the calculations are done.
              directory2="/FOLDER_RUNNING_EXAMPLE/"+str(i)+"/collision_"+str(c)+"/vibration_"+str(v)+"/rotation_"+str(j)+"/impact_parameter_"+str(b)+"/electronic_state_"+str(s)
              combined_fort=directory2+"/combined_fort.txt"
              with open(combined_fort,'w') as outfile:
                for file_index in filelist:
                  with open(filelist[file_index],'r') as infile:
                    content = infile.read()
                    outfile.write(content) 
              #read combined_fort.txt
              #directory2="/scratch.global/shuxx055/o3/rk4_complete/"+str(i)+"/collision_"+str(c)+"/vibration_"+str(v)+"/rotation_"+str(j)+"/impact_parameter_"+str(b)+"/electronic_state_"+str(s)
              #combined_fort=directory2+"/combined_fort.txt"
              with open(combined_fort) as f:
                fort30_file=[]
                for line in f:
                  fort30_file.append([x for x in line.split()])
              clean_list=[x for x in fort30_file if len(x)==15]
              clean_list2=[x for x in clean_list if x[7]!='NaN']
              energy=[x[7] for x in clean_list2] 
              total_energy=Counter(energy).most_common(1)[0][0]
              lower_bound=float(total_energy)-0.2
              upper_bound=float(total_energy)+0.2
              energy_conserved_list=[x for x in clean_list if lower_bound<=float(x[7])<=upper_bound]
              if (len(energy_conserved_list)<10000):
                print(i,c,v,j,b,s,k,'not enough calculations, have:',len(energy_conserved_list),'need: 10000',flush=True)
                #os.system("./gen2.script {0} {1} {2} {3} {4}".format(c,v,j,b,s))
                #sys.exit()
              else:
                final_list=energy_conserved_list[:10000]
                print(i,c,v,j,b,s,total_energy,flush=True)          
     
              #assign arrangement
              for line in range(len(arrange)):
                arrange[line]=0
              for line in range(10000):
                arr=int(final_list[line][1])
                vib=float(final_list[line][13])
                if arr==1 and vib!=999.0: 
                  arrange[0]+=1
                elif arr==2 and vib!=999.0: 
                  arrange[1]+=1
                elif arr==3 and vib!=999.0:
                  arrange[2]+=1
                elif vib==999.0:
                  arrange[3]+=1
              #assign electronic state 
              for line in range(len(electronic_state)):
                electronic_state[line]=0
              for line in range(10000):
                state=int(final_list[line][2])
                if state==1:
                  electronic_state[0]+=1
                elif state==2:
                  electronic_state[1]+=1
                elif state==3:
                  electronic_state[2]+=1
                elif state==4:
                  electronic_state[3]+=1
                elif state==5:
                  electronic_state[4]+=1
                elif state==6:
                  electronic_state[5]+=1
              #assign vibrational state 
              for line in range(10000):
                vibrational_state[line]=float(final_list[line][13])
              bins_vib=np.arange(-1,41,1)
              hist_vib,edges_vib=np.histogram(vibrational_state,bins_vib)
              #assign rotational state 
              for line in range(10000):
                rotational_state[line]=float(final_list[line][14])
              bins_rot=np.arange(-1,251,1)
              hist_rot,edges_rot=np.histogram(rotational_state,bins_rot)
              print(c,v,j,b,s,total_energy,*arrange,*electronic_state,*hist_vib,*hist_rot, sep=' ', file=file0, flush=True) 
    file0.close()            

  for i in 'CSDM','kCSDM6','kCSDM7':
    filename1=i+'_notdissociated.dat'
    filename2=i+'_dissociated.dat'
    file1=open(filename1,'w')
    file2=open(filename2,'w')
    for c in 4.0,4.5,5.0,5.5,6.0,6.5,7.0:
      for v in 0,5,10,15,20:
        for j in 1,7,13,19:
          for b in 1,2,3,4,5:
            for s in 1,2:
              #first, clean data
              filelist={}
              index=0
              for k in range(1,40):
                #!!!!!!Change the folder where the calculations are done.
                directory="/FOLDER_RUNNING_EXAMPLE/"+str(i)+"/collision_"+str(c)+"/vibration_"+str(v)+"/rotation_"+str(j)+"/impact_parameter_"+str(b)+"/electronic_state_"+str(s)+"/"+str(k)
                fort30=directory+"/fort.30"
                if os.path.exists(fort30):
                  filelist[index]=fort30
                  index=index+1
              #!!!!!!Change the folder where the calculations are done.
              directory2="/FOLDER_RUNNING_EXAMPLE/"+str(i)+"/collision_"+str(c)+"/vibration_"+str(v)+"/rotation_"+str(j)+"/impact_parameter_"+str(b)+"/electronic_state_"+str(s)
              combined_fort=directory2+"/combined_fort.txt"
              with open(combined_fort,'w') as outfile:
                for file_index in filelist:
                  with open(filelist[file_index],'r') as infile:
                    content = infile.read()
                    outfile.write(content)
              #read combined_fort.txt
              #directory2="/scratch.global/shuxx055/o3/rk4_complete/"+str(i)+"/collision_"+str(c)+"/vibration_"+str(v)+"/rotation_"+str(j)+"/impact_parameter_"+str(b)+"/electronic_state_"+str(s)
              #combined_fort=directory2+"/combined_fort.txt"
              with open(combined_fort) as f:
                fort30_file=[]
                for line in f:
                  fort30_file.append([x for x in line.split()])
              clean_list=[x for x in fort30_file if len(x)==15]
              clean_list2=[x for x in clean_list if x[7]!='NaN']
              energy=[x[7] for x in clean_list2]
              #find the most common energy
              total_energy=Counter(energy).most_common(1)[0][0]
              lower_bound=float(total_energy)-0.2
              upper_bound=float(total_energy)+0.2
              energy_conserved_list=[x for x in clean_list if lower_bound<=float(x[7])<=upper_bound]
              if (len(energy_conserved_list)<10000):
                print(i,c,v,j,b,s,k,'not enough calculations',flush=True)
                sys.exit()
              else:
                final_list=energy_conserved_list[:10000]
              final_list_nd=[x for x in final_list if float(x[13])!=999.0]
              final_list_d=[x for x in final_list if float(x[13])==999.0]
              print(i,c,v,j,b,s,total_energy,len(final_list_nd),len(final_list_d),len(final_list_nd)+len(final_list_d),flush=True)

              #assign arrangement
              for line in range(len(arrange)):
                arrange_nd[line]=0
                arrange_d[line]=0
              for line in range(len(final_list_nd)):
                arr=int(final_list_nd[line][1])
                vib=float(final_list_nd[line][13])
                if arr==1:
                  arrange_nd[0]+=1
                elif arr==2:
                  arrange_nd[1]+=1
                elif arr==3:
                  arrange_nd[2]+=1
                if vib==999.0:
                  arrange_nd[3]+=1
              for line in range(len(final_list_d)):
                arr=int(final_list_d[line][1])
                vib=float(final_list_d[line][13])
                if arr==1:
                  arrange_d[0]+=1
                elif arr==2:
                  arrange_d[1]+=1
                elif arr==3:
                  arrange_d[2]+=1
                if vib==999.0:
                  arrange_d[3]+=1
 
              print('two arrange(should be 0,a,b,1000):', arrange_nd[3],arrange_nd[0]+arrange_nd[1]+arrange_nd[2],arrange_d[3],arrange_nd[0]+arrange_nd[1]+arrange_nd[2]+arrange_d[3])
              #assign electronic state 
              for line in range(len(electronic_state)):
                electronic_state_nd[line]=0
                electronic_state_d[line]=0
              for line in range(len(final_list_nd)):
                state=int(final_list_nd[line][2])
                if state==1:
                  electronic_state_nd[0]+=1
                elif state==2:
                  electronic_state_nd[1]+=1
                elif state==3:
                  electronic_state_nd[2]+=1
                elif state==4:
                  electronic_state_nd[3]+=1
                elif state==5:
                  electronic_state_nd[4]+=1
                elif state==6:
                  electronic_state_nd[5]+=1
              for line in range(len(final_list_d)):
                state=int(final_list_d[line][2])
                if state==1:
                  electronic_state_d[0]+=1
                elif state==2:
                  electronic_state_d[1]+=1
                elif state==3:
                  electronic_state_d[2]+=1
                elif state==4:
                  electronic_state_d[3]+=1
                elif state==5:
                  electronic_state_d[4]+=1
                elif state==6:
                  electronic_state_d[5]+=1
              #assign vibrational state 
              for line in range(len(final_list_nd)):
                vibrational_state_nd[line]=float(final_list_nd[line][13])
              bins_vib_nd=np.arange(-1,41,1)
              hist_vib_nd,edges_vib_nd=np.histogram(vibrational_state_nd,bins_vib_nd)
              for line in range(len(final_list_d)):
                vibrational_state_d[line]=float(final_list_d[line][13])
              bins_vib_d=np.arange(-1,41,1)
              hist_vib_d,edges_vib_d=np.histogram(vibrational_state_d,bins_vib_d)
              #assign rotational state 
              for line in range(len(final_list_nd)):
                rotational_state_nd[line]=float(final_list_nd[line][14])
              bins_rot_nd=np.arange(-1,251,1)
              hist_rot_nd,edges_rot_nd=np.histogram(rotational_state_nd,bins_rot_nd)
              for line in range(len(final_list_d)):
                rotational_state_d[line]=float(final_list_d[line][14])
              bins_rot_d=np.arange(-1,251,1)
              hist_rot_d,edges_rot_d=np.histogram(rotational_state_d,bins_rot_d)
              print(c,v,j,b,s,total_energy,*arrange_nd,*electronic_state_nd,*hist_vib_nd,*hist_rot_nd, sep=' ', file=file1, flush=True)
              print(c,v,j,b,s,total_energy,*arrange_d,*electronic_state_d,*hist_vib_d,*hist_rot_d, sep=' ', file=file2, flush=True)
    file1.close()
    file2.close()


  #================================================================================
  #STEP 2:
  #  All the statistics analysis in the saved files in STEP 1 is now read into a list 
  #================================================================================
  
  #1. CSDM
  #read everything into CSDM
  #change the following folder to where run the calculation
  directory3="/FOLDER_RUNNING_EXAMPLE"
  csdmdata=directory3+"/CSDM.dat"
  with open(csdmdata) as f:
    csdm_list_str=[]
    for line in f:
      csdm_list_str.append([x for x in line.split()])
  csdm_list=[]
  for row in csdm_list_str:
    float_row=[]
    for element in row:
      float_row.append(float(element))
    csdm_list.append(float_row)

  #read everything into CSDM_nd
  #change the following folder to where run the calculation
  directory3="/FOLDER_RUNNING_EXAMPLE"
  csdmdata1=directory3+"/CSDM_notdissociated.dat"
  with open(csdmdata1) as f:
    csdm_nd_list_str=[]
    for line in f:
      csdm_nd_list_str.append([x for x in line.split()])
  csdm_nd_list=[]
  for row in csdm_nd_list_str:
    float_row=[]
    for element in row:
      float_row.append(float(element))
    csdm_nd_list.append(float_row)

  #read everything into CSDM_d
  #change the following folder to where run the calculation
  directory3="/FOLDER_RUNNING_EXAMPLE"
  csdmdata2=directory3+"/CSDM_dissociated.dat"
  with open(csdmdata2) as f:
    csdm_d_list_str=[]
    for line in f:
      csdm_d_list_str.append([x for x in line.split()])
  csdm_d_list=[]
  for row in csdm_d_list_str:
    float_row=[]
    for element in row:
      float_row.append(float(element))
    csdm_d_list.append(float_row)

  #c,v,j,b,s,total_energy => csdm_list[:][0]->csdm_list[:][5]
  #AB+C,BC+A,CA+B,A+B+C => csdm_list[:][6]->csdm_list[:][9]
  #final electronic state: Q1,Q2,Q3,Q4,Q5,Q6 => csdm_list[:][10]->csdm_list[:][15]
  #vibrational levels of [-1,0],[0,1],[1,2],...,[29,40] => csdm_list[:][16]->csdm_list[:][56]
  #rotational levels of [-1,0],[0,1],[1,2],...,[199,250] => csdm_list[:][57]->csdm_list[:][307]

  #================================================================================
  #STEP 3:
  #  In the list in STEP 2, initial conditions involve c,v,j,b,s
  #  In this step, we will combine the intial conditions for b and s. 
  #    (1).The reason to combine s is because in O+O2, the first two electronic states 
  #        of are degenerate, therefore, our trajectory calculations involve two initial
  #        conditions that each starts from one of the first two electronic states. 
  #        The results over the two electronic states are averaged. 
  #    (2).For b, which is imparact parameter, we use that to convert the # of trajectories 
  #        of each final state analysis into a cross section. 
  #        Therefore, to combine the results with b, we first convert all # of trajectories 
  #        into probabilities by dividing the # of trajectorirs in an ensemble, in the O+O2
  #        case, it is 10000. Notice this 10000 ensemble comes from the averaging over two 
  #        initial electronic states. 
  #        Then, the cross section is computed by, for example, eq 19 of the electronic structure paper
  #  Notice, before combining b and s, our initial conditions involve 7*5*4*5*2 = 1400 
  #    combinations for O+O2, 7 comes from 7 collision enegries, 5 comes from 5 vibrational states
  #    4 comes from 4 rotational states, second 5 comes from 5 impact parameters, 2 comes from 2 
  #    electronic states.
  #  After combining b and s, the combined list involves 7*5*4=140 combinations. 
  #  The final c,v,j list is saved in cvj_method, for example, cvj_csdm 
  #  We are also analyzing non-dissociated and dissociated trajectories, so there are also lists
  #    called cvj_method_nd and cvj_method_d, for example, cvj_csdm_nd, cvj_csdm_d
  #================================================================================

  #1======CSDM
  #CSDM
  #Create a dictionary to group the entries by their collision energy and vibrational level 
  in_elements1=0
  in_elements2=1
  in_elements3=2
  in_elements4=3 

  grouped_dict = {}
  for entry in csdm_list:
    for key in grouped_dict.keys():
      if entry[in_elements1] == key[0] and entry[in_elements2] == key[1] and entry[in_elements3] == key[2] and entry[in_elements4] == key[3]:
        grouped_dict[key].append(entry)
        break
    else:
      grouped_dict[(entry[in_elements1], entry[in_elements2],entry[in_elements3],entry[in_elements4])] = [entry] 
  # Combine the entries with identical vibrational level
  combined_list = []
  for key, value in grouped_dict.items():
    combined_entry = list(value[0])
    for i in range(len(combined_entry)):
      for j in range(1, len(value)):
        combined_entry[i] += float(value[j][i])
      combined_entry[i]=float(combined_entry[i])/len(value)
    combined_list.append(list(combined_entry))
  #convert the number of traj. into probability by dividing the total number of trajectories, which is 10000 in current run.
  for i in range(len(combined_list)): 
    for j in range(6,len(combined_list[i])): 
      combined_list[i][j]=combined_list[i][j]/10000
  #cvj_csdm is a list that have all information in terms of cross sections 
  #1. group up all trajectories with same c,v,j 
  grouped_dict = {} 
  for entry in combined_list: 
    for key in grouped_dict.keys(): 
      if entry[in_elements1] == key[0] and entry[in_elements2] == key[1] and entry[in_elements3] == key[2]: 
        grouped_dict[key].append(entry) 
        break
    else: 
      grouped_dict[(entry[in_elements1], entry[in_elements2],entry[in_elements3])] = [entry] 
  #2.get the list 
  cvj_csdm = []
  for key, value in grouped_dict.items():
    combined_entry = list(value[0])
    #the first 6 values are c,v,j,b,s,total_energy 
    for i in range(6):
      combined_entry[i]=0.0
      for j in range(len(value)): 
        combined_entry[i] += float(value[j][i])
      combined_entry[i]=combined_entry[i]/len(value)
    for i in range(6,len(combined_entry)): 
      combined_entry[i]=0.0
      for j in range(len(value)): 
        combined_entry[i] += float(math.pi*((value[j][3])**2-(value[j][3]-1)**2)*value[j][i]) 
    cvj_csdm.append(list(combined_entry))

  #CSDM_nd
  #Create a dictionary to group the entries by their collision energy and vibrational level 
  in_elements1=0
  in_elements2=1
  in_elements3=2
  in_elements4=3

  grouped_dict = {}
  for entry in csdm_nd_list:
    for key in grouped_dict.keys():
      if entry[in_elements1] == key[0] and entry[in_elements2] == key[1] and entry[in_elements3] == key[2] and entry[in_elements4] == key[3]:
        grouped_dict[key].append(entry)
        break
    else:
      grouped_dict[(entry[in_elements1], entry[in_elements2],entry[in_elements3],entry[in_elements4])] = [entry]
  # Combine the entries with identical vibrational level
  combined_list = []
  for key, value in grouped_dict.items():
    combined_entry = list(value[0])
    for i in range(len(combined_entry)):
      for j in range(1, len(value)):
        combined_entry[i] += float(value[j][i])
      combined_entry[i]=float(combined_entry[i])/len(value)
    combined_list.append(list(combined_entry))
  #convert the number of traj. into probability by dividing the total number of trajectories, which is 10000 in current run.
  for i in range(len(combined_list)):
    for j in range(6,len(combined_list[i])):
      combined_list[i][j]=combined_list[i][j]/10000
  #cvj_csdm is a list that have all information in terms of cross sections 
  #1. group up all trajectories with same c,v,j 
  grouped_dict = {}
  for entry in combined_list:
    for key in grouped_dict.keys():
      if entry[in_elements1] == key[0] and entry[in_elements2] == key[1] and entry[in_elements3] == key[2]:
        grouped_dict[key].append(entry)
        break
    else:
      grouped_dict[(entry[in_elements1], entry[in_elements2],entry[in_elements3])] = [entry]
  #2.get the list 
  cvj_csdm_nd = []
  for key, value in grouped_dict.items():
    combined_entry = list(value[0])
    #the first 6 values are c,v,j,b,s,total_energy 
    for i in range(6):
      combined_entry[i]=0.0
      for j in range(len(value)):
        combined_entry[i] += float(value[j][i])
      combined_entry[i]=combined_entry[i]/len(value)
    for i in range(6,len(combined_entry)):
      combined_entry[i]=0.0
      for j in range(len(value)):
        combined_entry[i] += float(math.pi*((value[j][3])**2-(value[j][3]-1)**2)*value[j][i])
    cvj_csdm_nd.append(list(combined_entry))

  #CSDM_d
  #Create a dictionary to group the entries by their collision energy and vibrational level 
  in_elements1=0
  in_elements2=1
  in_elements3=2
  in_elements4=3

  grouped_dict = {}
  for entry in csdm_d_list:
    for key in grouped_dict.keys():
      if entry[in_elements1] == key[0] and entry[in_elements2] == key[1] and entry[in_elements3] == key[2] and entry[in_elements4] == key[3]:
        grouped_dict[key].append(entry)
        break
    else:
      grouped_dict[(entry[in_elements1], entry[in_elements2],entry[in_elements3],entry[in_elements4])] = [entry]
  # Combine the entries with identical vibrational level
  combined_list = []
  for key, value in grouped_dict.items():
    combined_entry = list(value[0])
    for i in range(len(combined_entry)):
      for j in range(1, len(value)):
        combined_entry[i] += float(value[j][i])
      combined_entry[i]=float(combined_entry[i])/len(value)
    combined_list.append(list(combined_entry))
  #convert the number of traj. into probability by dividing the total number of trajectories, which is 10000 in current run.
  for i in range(len(combined_list)):
    for j in range(6,len(combined_list[i])):
      combined_list[i][j]=combined_list[i][j]/10000
  #cvj_csdm is a list that have all information in terms of cross sections 
  #1. group up all trajectories with same c,v,j 
  grouped_dict = {}
  for entry in combined_list:
    for key in grouped_dict.keys():
      if entry[in_elements1] == key[0] and entry[in_elements2] == key[1] and entry[in_elements3] == key[2]:
        grouped_dict[key].append(entry)
        break
    else:
      grouped_dict[(entry[in_elements1], entry[in_elements2],entry[in_elements3])] = [entry]
  #2.get the list 
  cvj_csdm_d = []
  for key, value in grouped_dict.items():
    combined_entry = list(value[0])
    #the first 6 values are c,v,j,b,s,total_energy 
    for i in range(6):
      combined_entry[i]=0.0
      for j in range(len(value)):
        combined_entry[i] += float(value[j][i])
      combined_entry[i]=combined_entry[i]/len(value)
    for i in range(6,len(combined_entry)):
      combined_entry[i]=0.0
      for j in range(len(value)):
        combined_entry[i] += float(math.pi*((value[j][3])**2-(value[j][3]-1)**2)*value[j][i])
    cvj_csdm_d.append(list(combined_entry))


  #================================================================================
  #STEP 4:
  #  All the combined list in terms of c,v,j, which are saved as cvj_method, cvj_method_nd
  #    and cvj_method_d lists in STEP 3, are now saved into a file called method_cvj.dat, 
  #    method_cvj_nd.dat, and method_cvj_d.dat
  #================================================================================

  #save all data 
  directory3="/scratch.global/shuxx055/o3/rk4_complete-5"
  filename=directory3+"/CSDM_cvj.dat"
  file0=open(filename,'w')
  for i in range(len(cvj_csdm)):
    print(cvj_csdm[i][0],cvj_csdm[i][1],cvj_csdm[i][2],cvj_csdm[i][3],cvj_csdm[i][5],cvj_csdm[i][6],cvj_csdm[i][7]+cvj_csdm[i][8],cvj_csdm[i][9],cvj_csdm[i][10]+cvj_csdm[i][11],cvj_csdm[i][12]+cvj_csdm[i][13]+cvj_csdm[i][14],cvj_csdm[i][15], sep=' ', file=file0, flush=True)
  file0.close()

  directory3="/scratch.global/shuxx055/o3/rk4_complete-5"
  filename=directory3+"/CSDM_cvj_nd.dat"
  file0=open(filename,'w')
  for i in range(len(cvj_csdm_nd)):
    print(cvj_csdm_nd[i][0],cvj_csdm_nd[i][1],cvj_csdm_nd[i][2],cvj_csdm_nd[i][3],cvj_csdm_nd[i][5],cvj_csdm_nd[i][6],cvj_csdm_nd[i][7]+cvj_csdm_nd[i][8],cvj_csdm_nd[i][9],cvj_csdm_nd[i][10]+cvj_csdm_nd[i][11],cvj_csdm_nd[i][12]+cvj_csdm_nd[i][13]+cvj_csdm_nd[i][14],cvj_csdm_nd[i][15], sep=' ', file=file0, flush=True)
  file0.close()

  directory3="/scratch.global/shuxx055/o3/rk4_complete-5"
  filename=directory3+"/CSDM_cvj_d.dat"
  file0=open(filename,'w')
  for i in range(len(cvj_csdm_d)):
    print(cvj_csdm_d[i][0],cvj_csdm_d[i][1],cvj_csdm_d[i][2],cvj_csdm_d[i][3],cvj_csdm_d[i][5],cvj_csdm_d[i][6],cvj_csdm_d[i][7]+cvj_csdm_d[i][8],cvj_csdm_d[i][9],cvj_csdm_d[i][10]+cvj_csdm_d[i][11],cvj_csdm_d[i][12]+cvj_csdm_d[i][13]+cvj_csdm_d[i][14],cvj_csdm_d[i][15], sep=' ', file=file0, flush=True)
  file0.close()

  #================================================================================
  #STEP 5:
  #  Plot the figures, and save them
  #  In the following case, we plot the relations between c,v and cross section of 
  #    electronic inelastic, i.e. the cross section of initial ground electronic state of O2
  #    into excited electronic state of O2 products
  #  And the relations between c,v and cross section of dissociation. 
  #================================================================================

  #plot figures
  x=np.zeros((35))
  y=np.zeros((35))
  colors=np.zeros((35))
  #CSDM_cvj_electronic_inelastic - not dissociated 
  # for each of rotational states:
  for j in 1,7,13,19:  
    index=0
    for i in range(len(cvj_csdm_nd)):
      # found the ones with target rotational states
      if cvj_csdm_nd[i][2]==j:
        # x is the initial c, y is the initial v
        # x and y both have length of 35 is becasue 
        # we have 7 collision energies and 5 vibrational states 
        # the cross section is saved in array colors 
        # cvj_csdm_nd[i][12]+cvj_csdm_nd[i][13]+cvj_csdm_nd[i][14] is becasue 
        # these three electronic states are degenerate
        x[index]=cvj_csdm_nd[i][0]
        y[index]=cvj_csdm_nd[i][1]
        colors[index]=cvj_csdm_nd[i][12]+cvj_csdm_nd[i][13]+cvj_csdm_nd[i][14]
        index=index+1
    # do subplots so we can add actual cross section numbers into the figure 
    fig,ax=plt.subplots()
    # do scatter plot with colors represent the cross section  
    ax.scatter(x, y, s=1200, c=colors, alpha=0.5, edgecolors='none')
    ax.set_xlabel('Collision Energy (eV)', fontsize=16)
    ax.set_ylabel('Vibrational Level of O$_2$', fontsize=16)
    ax.tick_params(axis='both', which='both', labelsize=16)
    # add numbers into each dot to show the actual cross section 
    # (x[i]-0.13,y[i]-0.29) is used to shift the positions of these numbers 
    # so that they are right on the dot. 
    for i,txt in enumerate(colors):
      ax.annotate('%.2f'%txt, (x[i]-0.17,y[i]-0.30), size=14, fontweight="bold")
    ax.set_xlim(3.7,7.3)
    ax.set_ylim(-2,22)
    name='csdm_nd_electronic_inelastic_j'+str(j)+'.png' 
    fig.subplots_adjust(bottom=0.2)
    plt.savefig(name,dpi=400)   

  #CSDM_cvj_dissociated
  for j in 1,7,13,19:
    index=0
    for i in range(len(cvj_csdm)):
      if cvj_csdm[i][2]==j:
        x[index]=cvj_csdm[i][0]
        y[index]=cvj_csdm[i][1]
        colors[index]=cvj_csdm[i][9]
        index=index+1
    fig,ax=plt.subplots()
    ax.scatter(x, y, s=1200, c=colors, alpha=0.5, edgecolors='none')
    ax.set_xlabel('Collision Energy (eV)', fontsize=16)
    ax.set_ylabel('Vibrational Level of O$_2$', fontsize=16)
    ax.tick_params(axis='both', which='both', labelsize=16)
    for i,txt in enumerate(colors):
      ax.annotate('%.2f'%txt, (x[i]-0.17,y[i]-0.30),size=14,fontweight="bold")
    ax.set_xlim(3.7,7.3)
    ax.set_ylim(-2,22)
    name='csdm_dissociated_j'+str(j)+'.png' 
    fig.subplots_adjust(bottom=0.2)
    plt.savefig(name,dpi=400)

  #inelastic - all 
  #CSDM_cvj_electronic_inelastic - not dissociated 
  for j in 1,7,13,19:
    index=0
    for i in range(len(cvj_csdm)):
      if cvj_csdm[i][2]==j:
        x[index]=cvj_csdm[i][0]
        y[index]=cvj_csdm[i][1]
        colors[index]=cvj_csdm[i][12]+cvj_csdm[i][13]+cvj_csdm[i][14]
        index=index+1
    fig,ax=plt.subplots()
    ax.scatter(x, y, s=1200, c=colors, alpha=0.5, edgecolors='none')
    ax.set_xlabel('Collision Energy (eV)', fontsize=16)
    ax.set_ylabel('Vibrational Level of O$_2$', fontsize=16)
    ax.tick_params(axis='both', which='both', labelsize=16)
    fig.subplots_adjust(bottom=0.2)
    for i,txt in enumerate(colors):
      ax.annotate('%.2f'%txt, (x[i]-0.17,y[i]-0.30), size=14, fontweight="bold")
    ax.set_xlim(3.7,7.3)
    ax.set_ylim(-2,22)
    name='csdm_electronic_inelastic_j'+str(j)+'.png'
    plt.savefig(name,dpi=400)

# ======================================================================================================================

if __name__ == '__main__':
    main()
           
