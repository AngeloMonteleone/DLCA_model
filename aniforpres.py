import numpy as np
import time
import matplotlib.pyplot as plt
import matplotlib.animation as animation
import random
import sys
from collections import Counter

L=8
broken = 0
displacements = [[0,1],[1,0],[0,-1],[-1,0]]
start = time.time()
part_frac = 0.2
tot = int(part_frac*(L**2))
T_STOP = 1000
vol = L*L
k=1e-1
alpha=1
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
    n_=counts[s]
    return n_/vol

def compute_moments(mass_list,n):
    counts = Counter(mass_list)
    ret = 0
    keys = counts.keys()
    for key in keys:
        ret += counts[key]*(key**n)
    return ret

def compute_S(mass_list,p):
    if(p<=0):
        print("wrong value of p")
        sys.exit()
    return compute_moments(mass_list,p)/compute_moments(mass_list,p-1)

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
    merged_indices = []
    split_index = -1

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
                split_index = part_ind
                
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
                    merged_indices.append(i)
                
    filtered_pos = [el for el in pos_list if el!=0]
    filtered_mass = [int(el) for el in mass_list if el!=0]
    return (filtered_pos,filtered_mass,merged_indices,split_index)

fig = plt.figure()
ax = fig.add_subplot()
ax.set_xlim(-1,L+1)
ax.set_ylim(-1,L+1)
x_data = [el[0] for el in positions]
y_data = [el[1] for el in positions]
scat = ax.scatter(x_data,y_data,s=200)
plt.grid()
t=0
# plt.show()
M0=[]
M1=[]
times=[]
n_s = [[] for i in range(0,5)]
def update(frame):
    global positions, masses, t, data_plot
    # print("test")
    newpositions,newmasses,merged_ind,split_ind = one_step(positions,masses,L,False)

    colors = np.array(['black' for mas in newmasses])

    # Color merged clusters green
    for idx in merged_ind:
        if 0 <= idx < len(colors):
            colors[idx] = 'green'

    if split_ind is not None and 0 <= split_ind < len(colors):
        colors[split_ind] = 'red'
        
    t+=1/len(masses)
    # print(compute_moments(masses,1))
    x_data = [el[0] for el in newpositions]
    y_data = [el[1] for el in newpositions]
    data = np.stack([x_data, y_data]).T
    scat.set_offsets(data)
    scat.set_color(colors)
    M0.append(compute_moments(newmasses,0))
    M1.append(compute_moments(newmasses,1))
    for i in range(0,5):
        n_s[i].append(compute_data(newmasses,i))
    times.append(t)
    ax.set_title(r'$VM_0$' + "={}".format(M0[-1])+r', $VM_1$' + "={}, t= {:.3f}".format(M1[-1],t))
    positions = newpositions
    masses = newmasses
    return (scat)

ani = animation.FuncAnimation(fig=fig, func=update, frames=T_STOP, interval=200, repeat=False)
# plt.show()
ani.save("pres/animation_test.gif")
print("Elapsed: {:.5f}".format(time.time()-start))

figg = plt.figure()
axx = figg.add_subplot()
axx.plot(times,M0,label=r'$VM_0$')
axx.plot(times,M1,label=r'$VM_1$')
axx.set_xlabel("t")
axx.grid()
axx.legend()
plt.savefig("pres/plot_test.png")

figg = plt.figure()
axx = figg.add_subplot()
for i in range(1,5):
    axx.plot(times,n_s[i],label=r'$n_' + "{}".format(i) + r'$')
axx.set_xlabel("t")
axx.grid()
axx.legend()
# plt.show()
plt.savefig("pres/plot_test_ns.png")