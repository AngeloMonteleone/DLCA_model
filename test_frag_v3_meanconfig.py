import numpy as np
import time
import matplotlib.pyplot as plt
import matplotlib.animation as animation
import random
import sys
from collections import Counter

L = 48
displacements = [[0,1],[1,0],[0,-1],[-1,0]]
start = time.time()
part_frac = 0.2
tot = int(part_frac*(L**2))
T_STOP = 200000
vol=L**2
k=5*1e-4
alpha=-0.5
steady_limit = 40000
# only alpha and k are parameters of the simulation, all the rest are theoretical results for the model
y=(alpha+2)**(-1)

def init_positions(size,frac):
    if(frac>1 or frac<0):
        print("invalid fraction value")
        sys.exit()
    N=size**2
    num_part= int(N*frac)
    print("Positioning {} particles".format(num_part))
    ret = []
    for i in range(0,num_part):
        while(True):
            new_part = [random.randint(0,size-1),random.randint(0,size-1)]
            if(new_part in ret):
                # print("{} already present".format(new_part))
                pass
            else:
                ret.append(new_part)
                break
    return (ret,np.ones(num_part))

def compute_data(mass_list,s):
    counts = Counter(mass_list)
    n_=counts[s]
    return n_/vol

def compute_moments(mass_list,n):
    counts = Counter(mass_list)
    # print(counts)
    #I am still not sure about what the volume really is here
    ret = 0
    keys = counts.keys()
    for key in keys:
        ret += counts[key]*(key**n)
    # return ret/(L**2)
    return ret

def compute_S(mass_list,p):
    if(p<=0):
        print("wrong value of p")
        sys.exit()
    return compute_moments(mass_list,p)/compute_moments(mass_list,p-1)

# displacements = [np.array([0,1]),np.array([1,0]),np.array([0,-1]),np.array([-1,0])]

def one_step(pos_list,mass_list,size,printinfo):
    global broken
    if(printinfo):
        print(pos_list)
        print(mass_list)
    fragments = []
    fragments_masses = []
    # for part in pos_list:
    part_ind = random.randint(0,len(pos_list)-1)

    if (random.uniform(0,1)<0.5):
        dir = random.randint(0,3)
        
        for ind in [0,1]:
            pos_list[part_ind][ind] = (pos_list[part_ind][ind]+displacements[dir][ind])%size
    else:
        S = mass_list[part_ind]

        if(S>1):
            u=random.uniform(0,1)
            
            if(printinfo):
                print("u: {}".format(u))
                print("prob: {}".format(k*(S-1)*(S**alpha)))
            
            p = min(1.0, k*(S-1)*(S**alpha))
            
            if(u < p):
                broken+=1
                s_broken = random.randint(1,S-1)

                if(printinfo):
                    print("\tbreaking particle with index {}, mass {} at position {}".format(part_ind, S, pos_list[part_ind]))

                fragments.append([random.randint(0,size-1),random.randint(0,size-1)])
                fragments_masses.append(s_broken)

                if(printinfo):
                    print("\tmasslist before updating: {}".format(mass_list))

                mass_list[part_ind] = S-s_broken
                
                if(printinfo):
                    print("\tmasslist after updating: {}".format(mass_list))
                    print("\tfragments: {}".format(fragments))
                    print("\tfragments masses: {}".format(fragments_masses))
    if(printinfo):
        print("positions before: {}".format(pos_list))
    pos_list += fragments
    if(printinfo):
        print("positions after: {}".format(pos_list))
    
    if(printinfo):
        print("masses before: {}".format(mass_list))
    mass_list = np.concatenate((mass_list,fragments_masses))
    if(printinfo):
        print("masses after: {}".format(mass_list))

    #check for overlaps
    num_clusters = len(pos_list)
    for i in range(0,num_clusters):
        if(pos_list[i]!=0):
            for j in range(i+1,num_clusters):
                if(pos_list[j]==pos_list[i]):
                    mass_list[i] = mass_list[i] + mass_list[j]
                    pos_list[j] = 0
                    mass_list[j] = 0
                
    filtered_pos = [el for el in pos_list if el!=0]
    filtered_mass = [int(el) for el in mass_list if el!=0]
    # print(pos_list)
    # print(mass_list)
    # print(filtered_pos)
    # print(filtered_mass)
    return (filtered_pos,filtered_mass)

repetitions = 5
time_step_print = 20000
save_data = 400
N_saves = int(T_STOP/save_data)
print("N_saves: {}".format(N_saves))
s_plot_avg = np.zeros(N_saves)
n_plot_avg = np.zeros(N_saves)
ns_plot_avg = np.zeros(N_saves)

#ATTENTION: the quantities on the x and y axes for the scaling plot are products of things. Unless the quantities are uncorrelated, doing the average
#of the product or the product of the averages may change. The results for the scaling in fact are sometimes meaningless (other times they seem very good)
#TO DO: substitute by doing the product of the averages, it should solve
N_scaling = int(T_STOP/ time_step_print)
j_start = 2
j_range = range(j_start,15)

S_2_avg = np.zeros(N_scaling)
n_jt_avg = [np.zeros(N_scaling) for i in j_range]
# scaling_x_avg = [np.zeros(len(j_range)) for i in range(0,N_scaling)]
# scaling_y_avg = [np.zeros(len(j_range)) for i in range(0,N_scaling)]

taus_steady = np.zeros(int(T_STOP/time_step_print))
for rep in range(0,repetitions):
    print("reptition#{}".format(rep))
    # times = []
    times_to_divide_tau = []
    # scaling_x = []
    # scaling_y = []
    s_plot = []
    S_2 = []
    n_plot = []
    ns_plot = []
    n_jt = [[] for i in j_range]
    
    t=0
    S_steady = 0
    n_steady = 0
    broken = 0
    count = 0
    steady_state=False
    positions,masses = init_positions(L,part_frac)
    M_1 = compute_moments(masses,1)
    taus = []
    for i in range(0,T_STOP):
        if((i+1)%time_step_print==0):
            taus.append(t)
            S_2.append(compute_S(masses,2))
            print(i)
            # scaling_x.append([])
            # scaling_y.append([])
            for j in j_range:
                # S_jt[j].append(compute_S(masses,j))
                n_jt[j-j_start].append(compute_data(masses,j))
            #     scaling_x[-1].append(j/S_jt)
            #     scaling_y[-1].append(compute_data(masses,j)*(S_jt**2))

        positions,masses = one_step(positions,masses,L,False)
        
        # print(positions)
        # t+=1/(len(masses)*tau)
        t+=1/(len(masses))
        if(i%save_data==0):
            times_to_divide_tau.append(t)
            s_plot.append(compute_S(masses,2))
            n_plot.append(compute_moments(masses,0))
            ns_plot.append(s_plot[-1]*n_plot[-1])
            if(i>steady_limit):
                S_steady+= s_plot[-1]
                n_steady+=n_plot[-1]
                count+=1
                if(not(steady_state)):
                    print("steady state at:{}".format(i))
                    tau = t
                    steady_state=True

    for j in j_range:
        n_jt_avg[j-j_start] += np.array(n_jt[j-j_start])

    S_steady/=count
    n_steady/=count
    print("S_STEADY: {}".format(S_steady))
    # tau = S_steady/(M_1*A)#questo mi sa che è sbagliato, potrebbe avere senso semplicemente registrare il tempo in cui si entra nello steady state
    print("TAU: {}".format(tau))
    times_divided_tau = np.array(times_to_divide_tau)/tau

    S_2_avg += np.array(S_2)
    s_plot_avg = s_plot_avg + np.array(s_plot)/S_steady
    n_plot_avg = n_plot_avg + np.array(n_plot)/S_steady
    ns_plot_avg = ns_plot_avg + np.array(ns_plot)/(S_steady**2)
    taus_steady += np.array(taus)/tau
    print("amount broken: {}".format(broken))
    
    # for i in range(0,len(scaling_x)):
    #     scaling_x_avg[i] += np.array(scaling_x[i])
    #     scaling_y_avg[i] += np.array(scaling_y[i])

for j in j_range:
    # S_jt_avg[j] /= repetitions
    n_jt_avg[j-j_start] /= repetitions

S_2_avg/=repetitions

scaling_x = []
scaling_y = []
for i in range(0, N_scaling):
    scaling_x.append([])
    scaling_y.append([])
    for j in j_range:
        scaling_x[-1].append(j/S_2_avg[i])
        scaling_y[-1].append(n_jt_avg[j-j_start][i]*(S_2_avg[i]**2))

fig = plt.figure()
ax = fig.add_subplot()
s_plot_avg = s_plot_avg/repetitions
n_plot_avg = n_plot_avg/repetitions
ax.loglog(times_divided_tau,s_plot_avg,label=r'$\hat{s}$')
ax.loglog(times_divided_tau,n_plot_avg,label=r'$\hat{n}$')
ax.loglog(times_divided_tau,ns_plot_avg/repetitions,label=r'$\hat{n}\hat{s}$')
ax.set_xlabel(r'$\hat{t}$')
ax.set_xlim(1e-2,max(times_divided_tau))
plt.legend()
plt.grid()
plt.show()
# plt.savefig("pres/AVG{}_sn_plot_L{}_alpha{}_k{}.png".format(repetitions,L,alpha,k))

fig = plt.figure()
ax = fig.add_subplot()
ax.set_xlabel(r'$j/S(k,t)$')
ax.set_ylabel(r'$n_j(k,t)S^2(k,t)$')
taus_steady/=repetitions
for i in range(0,len(scaling_x)):
    ax.loglog(scaling_x[i],scaling_y[i],'o',label=r'$\hat{t}$'+"={:.3f}".format(taus_steady[i]))
plt.grid()
plt.legend()
plt.show()
# plt.savefig("pres/AVG{}_scaling_L{}_alpha{}_k{}.png".format(repetitions,L,alpha,k))

print("Elapsed: {:.5f}".format(time.time()-start))