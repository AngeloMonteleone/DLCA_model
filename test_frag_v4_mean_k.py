import numpy as np
import time
import matplotlib.pyplot as plt
import matplotlib.animation as animation
import random
import sys
from collections import Counter

L=48
displacements = [[0,1],[1,0],[0,-1],[-1,0]]
start = time.time()
part_frac = 0.2
tot = int(part_frac*(L**2))
T_STOP = 200000
alpha=-0.5
vol = L*L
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
    # print(counts)
    # print(counts.keys())
    # print(counts.values())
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

def one_step(pos_list,mass_list,size,printinfo,k):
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

save_data = 2000
N_saves = int(T_STOP/save_data)
print("N_saves: {}".format(N_saves))

#ATTENTION: the quantities on the x and y axes for the scaling plot are products of things. Unless the quantities are uncorrelated, doing the average
#of the product or the product of the averages may change. The results for the scaling in fact are sometimes meaningless (other times they seem very good)
#TO DO: substitute by doing the product of the averages, it should solve
# k_to_try = [1e-9,1e-8,1e-7,1e-6,1e-5]
# steady_states = [125000,100000,60000,40000,20000]
# k_to_try = [1e-8,1e-7,1e-6,5e-6,1e-5,5e-5,1e-4]
# steady_states = [100000,60000,40000,30000,30000,30000,30000]
k_to_try = [5e-6,1e-5,5e-5,1e-4,5e-4,1e-3]
steady_states = [50000,50000,50000,50000,50000,50000]
repetitions = len(k_to_try)
S_k_infty = np.zeros(len(k_to_try))
S_k_infty_1 = np.zeros(len(k_to_try))
n_k_infty = np.zeros(len(k_to_try))
# scaling_x = []
# scaling_y = []
for rep in range(0,repetitions):
    # scaling_x.append([])
    # scaling_y.append([])
    k=k_to_try[rep]
    print("reptition#{}".format(rep))
    # times = []
    times_to_divide_tau = []
    S_2 = []
    # scaling_x = []
    # scaling_y = []
    # n_jt = [[] for i in j_range]
    
    t=0
    S_steady = 0
    S_steady_1 = 0
    n_steady = 0
    broken = 0
    count = 0
    steady_state=False
    positions,masses = init_positions(L,part_frac)
    M_1 = compute_moments(masses,1)
    
    for i in range(0,T_STOP):
        positions,masses = one_step(positions,masses,L,False,k)
        t+=1/len(masses)
        if(i%10000==0):
            print(i)
        if(i%save_data==0):
            if(i>steady_states[rep]):
                S_steady+=compute_S(masses,2)
                S_steady_1+=compute_S(masses,1)
                n_steady+=compute_moments(masses,0) #CHECK WELL WHAT ARE MOMENTS AND MASSES CLUSTER SIZE DISTRIBUTION
                count+=1
                if(not(steady_state)):
                    print("steady state at:{}".format(i))
                    tau = t
                    steady_state=True

    S_steady/=count
    S_steady_1/=count
    n_steady/=count
    print("S_STEADY: {}".format(S_steady))
    print("TAU: {}".format(tau))
    
    # for j in range(1,15):
    #     scaling_x[-1].append(j/S_steady)
    #     scaling_y[-1].append(compute_data(masses,j)*(S_steady**2))
    #     print(compute_data(masses,j))
    # print(scaling_x[-1])
    # print(scaling_y[-1])

    print("amount broken: {}".format(broken))
    S_k_infty[rep] = S_steady
    S_k_infty_1[rep] = S_steady_1
    n_k_infty[rep] = n_steady

fig = plt.figure()
ax = fig.add_subplot()

coeffs_S,cov_S = np.polyfit(np.log10(k_to_try), np.log10(S_k_infty), 1, cov=True)
slope, intercept = coeffs_S
slope_err, intercept_err = np.sqrt(np.diag(cov_S))
k_fit = np.logspace(np.log10(min(k_to_try)),np.log10(max(k_to_try)), 200)
S_fit = 10**intercept * k_fit**slope
ax.loglog(k_to_try, S_k_infty, 'o--', label=r'$S_2(k,\infty)$',color='blue')
ax.loglog(k_fit, S_fit, '-',label=r'$y_{\text{fit}}$'+f"={slope:.3f}±{slope_err:.3f}",color='blue')

coeffs_S1,cov_S1 = np.polyfit(np.log10(k_to_try), np.log10(S_k_infty_1), 1, cov=True)
slope, intercept = coeffs_S1
slope_err, intercept_err = np.sqrt(np.diag(cov_S1))
k_fit = np.logspace(np.log10(min(k_to_try)),np.log10(max(k_to_try)), 200)
S_fit = 10**intercept * k_fit**slope
ax.loglog(k_to_try, S_k_infty_1, 'o--', label=r'$S_1(k,\infty)$',color='red')
ax.loglog(k_fit, S_fit, '-',label=r'$y_{\text{fit}}$'+f"={slope:.3f}±{slope_err:.3f}",color='red')

coeffs_n, cov_n = np.polyfit(np.log10(k_to_try), np.log10(n_k_infty), 1, cov=True)
slope, intercept = coeffs_n
slope_err, intercept_err = np.sqrt(np.diag(cov_n))
k_fit = np.logspace(np.log10(min(k_to_try)), np.log10(max(k_to_try)), 200)
S_fit = 10**intercept * k_fit**slope
ax.loglog(k_to_try, n_k_infty, 'o--', label=r'$M_0(k,\infty)$',color='green')
ax.loglog(k_fit, S_fit, '-',label=r'$y_{\text{fit}}$'+f"={slope:.3f}±{slope_err:.3f}",color='green')

ax.set_xlabel("k")
print(coeffs_n)
plt.grid()
plt.legend()
plt.show()

# fig = plt.figure()
# ax = fig.add_subplot()
# ax.set_xlabel(r'$j/S(k,\infty)$')
# ax.set_ylabel(r'$n_j(k,\infty)S^2(\infty,t)$')
# for i in range(0,repetitions):
#     ax.loglog(scaling_x[i],scaling_y[i],'o',label=r'$\ln(k)$' + "={}".format(k_to_try[i]))
# plt.grid()
# plt.legend()
# plt.show()

# plt.savefig("pres/scaling_steady_{}_alpha{}_k{}.png".format(L,alpha,k))
print("Elapsed: {:.5f}".format(time.time()-start))