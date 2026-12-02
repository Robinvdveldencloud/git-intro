"""
Created on Wed Nov 25 14:21:15 2026

@author: robin
"""


#imports
import numpy as np 
from gas_visualizer import GasVisualizer

# Initial positions and velocities for three particles.
steps_per_frame = 100!
box_size = 100
radius = 1
mass = 1
absolute_velocity = 5

#r = np.array([[0,0],[10,10],[-5,5]],dtype = float)
#v = np.array([[2,2],[-1,2],[0.5,-1.5]],dtype = float)

#generating random positions and velocities
N = 100
rng = np.random.default_rng()

limit = box_size / 2 - radius               # largest allowed center coordinate
#determening xpos 
x_r_left = rng.uniform(-limit, 0, size = (int(N/2)))
x_r_right = rng.uniform(0, limit, size=(int(N/2)))
#determening hpos
height_r_left = rng.uniform(-limit, limit, size =(int(N/2)))
height_r_right = rng.uniform(-limit, limit, size=(int(N/2)))
#adding positions into 1 array
r_left = np.column_stack((x_r_left, height_r_left))
r_right = np.column_stack((x_r_right, height_r_right))
r = np.vstack((r_left,r_right))
#velocity calculation
theta = rng.uniform(0,(2*np.pi), size = N)
v_x = absolute_velocity * np.cos(theta)
v_y = absolute_velocity * np.sin(theta)
v = np.column_stack((v_x,v_y))    # shape (N, 2)

#visualizer box given in task
visualizer = GasVisualizer(box_size=box_size, radius=radius,steps_per_frame=steps_per_frame)

#delta time in euler steps
dt = 0.1

#filled status
filled = np.zeros(N)
filled[:int(N/2)] = 1

#funtions
#wall collision check
def wall_collisions(r,v, radius, box_size):
    """
    Checks if molecule collides with box edge, 
    if true flip speed relevant to said edge
    example: if y_i = y_upperboxedge -> vy_i=-vy_i
    """
   
    #defining edge for center
    limit = (box_size/2) - radius
    
    #wall check
    neg_wall_touched = (r<0) & (np.abs(r) >= limit) & (v<0)
    pos_wall_touched = (r>0) & (np.abs(r) >= limit) & (v>=0)
    collision = neg_wall_touched | pos_wall_touched
    
    #switching and returning new velocity
    v[collision] *= -1
    return v

def resolve_collisions(r,v,radius):
    """
    Checks if molecule collides with another molecule.
    Does NOT check collissions twice(checks collision of molecule 1 with 2 but not 2 with 1)
    """ 
    
    for i in range(len(r)):
        for j in range(i+1,len(r)):
            distance = np.sqrt((r[i][0]-r[j][0])**2 + (r[i][1]-r[j][1])**2)
            
            if distance > (2 * radius) or np.dot((r[i]-r[j]),(v[i]-v[j])) >= 0 :
                continue
            
            else:
                vi_after = v[i] - (r[i]-r[j]) * (np.dot((v[i]-v[j]),(r[i]-r[j]))) / distance**2
                
                vj_after = v[j] - (r[j]-r[i]) * (np.dot((v[j]-v[i]),(r[j]-r[i]))) / distance**2

                v[i] = vi_after
                
                v[j] = vj_after
        
    return v
        
    
    
    """
    import numpy as np
    distance = []

    for i in range(len(coordinates)): #outer loop 
        x_i,y_i = coordinates[i] 
    
        for j in range(i+1,len(coordinates)):#inner loop
            x_j,y_j = coordinates[j]
            #calculating the distance between the two points
            distance_new = ((x_i-x_j) ** 2 + (y_i-y_j) ** 2) ** 0.5
            #appending this 'new" distance between the two last points to the distances
            distance.append(distance_new)

    #printing the average distance
    print(np.mean(distance))
"""

#update simulation is the moving image made by the code given in task
def update_simulation():
    """
    Advance all positions by one time step. 
    Then, flip the velocities depending on collisions.
    """
    r[:] += v * dt
    v[:] = wall_collisions(r,v,radius,box_size) 
    v[:] = resolve_collisions(r,v,radius)
    #kinetic energy calculations
    total_kinetic_energy = 0
    for i in range(len(v)):
        
        total_kinetic_energy += 0.5 * (v[i][0]**2 + v[i][1]**2)
    
    #printing kinetic energy
    print(total_kinetic_energy, end = '\r',  flush = True)
    #ik print kinetische energie nog niet omdat dit de code best wat trager maakt

#commentje om te testen


visualizer.run(r, update_simulation,filled = filled)
