import numpy as np
import matplotlib.pyplot as plt
from numba import njit

@njit(inline='always')
def local_solver(u1, u2, s, h):
    """
    Godunov-based local solver for the Eikonal equation: 
    |grad T| = s
    """
    if abs(u1 - u2) < s * h:
        return (u1 + u2 + np.sqrt(2.0 * (s * h)**2 - (u1 - u2)**2)) * 0.5
    else:
        return min(u1, u2) + s * h

@njit
def sweep_diagonal(t, s, nx, ny, h, di, dj):
    """
    Diagonal sweeping following Detrixhe et al. (2013).
    di, dj: directions (+1 or -1)
    """
    # Total number of diagonals
    for k in range(nx + ny - 1):
        # Parallelizable loop for nodes on the same diagonal
        # m_i + m_j = k
        low = max(0, k - (ny - 1))
        high = min(k, nx - 1)
        
        for m_i in range(low, high + 1):
            m_j = k - m_i
            
            # Map back to grid indices based on sweep direction
            i = m_i if di == 1 else (nx - 1 - m_i)
            j = m_j if dj == 1 else (ny - 1 - m_j)
            
            # Use neighboring values (using large value if out of bounds)
            # FSM uses values from the 'current' or 'previous' sweep
            left  = t[i-1, j] if i > 0 else 1e9
            right = t[i+1, j] if i < nx-1 else 1e9
            up    = t[i, j-1] if j > 0 else 1e9
            down  = t[i, j+1] if j < ny-1 else 1e9
            
            ux = min(left, right)
            uy = min(up, down)
            
            t_new = local_solver(ux, uy, s[i, j], h)
            if t_new < t[i, j]:
                t[i, j] = t_new

def eikonal_fsm_2d(vel, source_pos, h, n_iter=2):
    """
    Main FSM Driver with diagonal sweeping methodology.
    """
    nx, ny = vel.shape
    slowness = 1.0 / vel
    
    # 1. Initialize Traveltime Mesh
    t = np.full((nx, ny), 1e9, dtype=np.float64)
    
    # 2. Source Initialization (3x3 cluster + sub-grid mapping)
    src_i_float = source_pos[0] / h
    src_j_float = source_pos[1] / h
    i0, j0 = int(round(src_i_float)), int(round(src_j_float))
    
    for i in range(max(0, i0-1), min(nx, i0+2)):
        for j in range(max(0, j0-1), min(ny, j0+2)):
            dist = np.sqrt((i*h - source_pos[0])**2 + (j*h - source_pos[1])**2)
            t[i, j] = dist * slowness[i0, j0]

    # 3. Four-sweep logic (Diagonal)
    directions = [(1, 1), (-1, 1), (-1, -1), (1, -1)]

    for _ in range(n_iter):
        for di, dj in directions:
            sweep_diagonal(t, slowness, nx, ny, h, di, dj)
            
    return t

# --- Testing Phase ---

if __name__ == "__main__":
    # Grid parameters
    nx, ny = 200, 200
    h = 10.0  # meters
    
    # Create a velocity model (highly contrasted media)
    v_model = np.full((nx, ny), 2000.0) # Background 2000 m/s
    v_model[80:120, :] = 1000.0        # Low velocity layer
    v_model[140:, 100:] = 4000.0       # High velocity block
    
    source = (100.0 * h, 10.0 * h) # Source at center-top
    
    # Solve
    traveltimes = eikonal_fsm_2d(v_model, source, h)
    
    # Plotting
    plt.figure(figsize=(10, 8))
    im = plt.imshow(traveltimes.T, origin='lower', extent=[0, nx*h, 0, ny*h], cmap='jet')
    plt.colorbar(im, label='Traveltime (s)')
    
    # Add wavefront contours
    contours = plt.contour(traveltimes.T, levels=20, colors='white', 
                          extent=[0, nx*h, 0, ny*h], linewidths=0.5)
    plt.title("2D Eikonal FSM - Traveltime Field")
    plt.xlabel("X (m)")
    plt.ylabel("Y (m)")
    plt.scatter([source[0]], [source[1]], color='red', marker='*', s=100, label='Source')
    plt.legend()
    plt.show()