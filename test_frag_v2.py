import numpy as np
import time
import matplotlib.pyplot as plt
import matplotlib.animation as animation
import random
import sys
from collections import Counter

L=48
broken = 0
displacements = [[0,1],[1,0],[0,-1],[-1,0]]
start = time.time()
part_frac = 0.2
tot = int(part_frac*(L**2))
T_STOP = 200000
vol = L*L
k=5e-4
alpha=-0.5
# only alpha and k are parameters of the simulation, all the rest are theoretical results for the model
y=(alpha+2)**(-1)
print("y: {}".format(y))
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

positions,masses = init_positions(L,part_frac)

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
            
            p=min(1.0, k*(S-1)*(S**alpha))
            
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

# times = []
times_to_divide_tau = []
s_plot = []
n_plot = []
ns_plot = []
t=0
scaling_x = []
scaling_y = []
time_step_print = 5000
save_data = 100
S_steady = 0
n_steady = 0
count = 0
steady_state=False
steady_info = []
check_steady_state = []
avg_steady = []
x_axis_steady = []
steady_limit = 40000
for i in range(0,T_STOP):    
    positions,masses = one_step(positions,masses,L,False)
    t+=1/len(masses)
    S_jt = compute_S(masses,2)
    if(i==steady_limit):
        tau = t

    check_steady_state.append(S_jt)
    if(len(check_steady_state)==200):
        # print("mean S over last 10 instants: {}".format(sum(check_steady_state)/len(check_steady_state)))
        avg_steady.append(sum(check_steady_state)/len(check_steady_state))
        x_axis_steady.append(i)
        check_steady_state=[]

    if(i%time_step_print==0):
        print(i)
        # scaling_x.append([])
        # scaling_y.append([])
        # for j in range(3,15):
        #     scaling_x[-1].append(j/S_jt)
        #     scaling_y[-1].append(compute_data(masses,j)*(S_jt**2))
    
    # if(i%save_data==0):
    #     times_to_divide_tau.append(t)
    #     # times.append(t)
    #     s_plot.append(S_jt)
    #     n_plot.append(compute_moments(masses,0))
    #     ns_plot.append(s_plot[-1]*n_plot[-1])
        
    if(i>steady_limit):
        S_steady+= S_jt
        n_steady+=compute_moments(masses,0)
        count+=1
        # if(broken>broken_limit):
        #     # print(s_plot[-1])
        #     S_steady+=s_plot[-1]
        #     n_steady+=n_plot[-1]
        #     count+=1
        #     if(not(steady_state)):
        #         steady_info.append([1,])
        #         print("steady state at:{}".format(i))
        #         tau = i
        #         steady_state=True
        # #steady state arises when cluster begin to break often

fig_st = plt.figure()
ax_st = fig_st.add_subplot()
ax_st.plot(x_axis_steady,avg_steady)
ax_st.set_xlabel("timestep number")
ax_st.set_ylabel("Average of S(k,t) over last 1000 timesteps")
ax_st.grid()
plt.show()
# print("amount broken: {}".format(broken))
S_steady/=count
n_steady/=count
print("S_STEADY: {}".format(S_steady))
print("n_STEADY: {}".format(n_steady))
print("TAU: {}".format(tau))
times_divided_tau = np.array(times_to_divide_tau)/tau
# fig = plt.figure()
# ax = fig.add_subplot()
# x_data = [el[0] for el in positions]
# y_data = [el[1] for el in positions]
# scat = ax.scatter(x_data,y_data)
# plt.grid()
# t=0
# # plt.show()

# def update(frame):
#     global positions, masses, t, data_plot
#     # print("test")
#     newpositions,newmasses = one_step(positions,masses,L,False)
#     t+=1/len(masses)
#     # print(compute_moments(masses,1))
#     x_data = [el[0] for el in newpositions]
#     y_data = [el[1] for el in newpositions]
#     data = np.stack([x_data, y_data]).T
#     scat.set_offsets(data)
#     ax.set_title(r'$M_0$' + "={}, t= {:.3f}".format(compute_moments(newmasses,0),t))
#     positions = newpositions
#     masses = newmasses
#     return (scat)

# ani = animation.FuncAnimation(fig=fig, func=update, frames=T_STOP, interval=10, repeat=False)
# plt.show()

# fig = plt.figure()
# ax = fig.add_subplot()
# times_to_divide_tau=np.array(times_to_divide_tau)
# ax.plot(np.log10(times_divided_tau),np.log10(np.array(s_plot)/S_steady),label="s")
# ax.plot(np.log10(times_divided_tau),np.log10(np.array(n_plot)/S_steady),label="n")
# ax.plot(np.log10(times_divided_tau),np.log10(np.array(ns_plot)/(S_steady**2)),label="ns")
# ax.set_xlabel(r'$t$')
# plt.legend()
# plt.grid()
# plt.show()
# plt.savefig("sn_plot_L{}_alpha{}_k{}.png".format(L,alpha,k))

# fig = plt.figure()
# ax = fig.add_subplot()
# for i in range(0,len(scaling_x)):
#     ax.scatter(np.log10(scaling_x[i]),np.log20(scaling_y[i]),label="t={}".format(i*time_step_print))
# plt.grid()
# plt.legend()
# plt.show()
# plt.savefig("scaling_L{}_alpha{}_k{}.png".format(L,alpha,k))

print("Elapsed: {:.5f}".format(time.time()-start))