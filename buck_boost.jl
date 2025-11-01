# 1. IMPORT PACKAGES
# ===================
# We use DifferentialEquations for the ODE solver (replaces Scipy)
# and Plots for visualization (replaces Matplotlib)
using DifferentialEquations
using Plots

# 2. DIFFERENTIAL EQUATIONS
# =========================
# In Julia, the standard "in-place" function signature for performance is:
# f!(du, u, p, t)
# - du: The derivative vector (that we will write into)
# - u:  The current state vector [i, v]
# - p:  A tuple or struct of parameters [L, R, C, Uav, E]
# - t:  The current time
function buck_boost_clamped!(du, u, p, t)
    # Unpack parameters
    L, R, C, Uav, E = p
    
    # Unpack state variables (more readable)
    i, v = u

    # --- Start of Python Logic Translation ---

    # Calculate original derivatives
    di_dt = (E * Uav) / L + (1 - Uav) * v / L
    
    # use i_eff = max(i, 0) to avoid small negative numerical jitter
    i_eff = max(i, 0.0)
    dv_dt = - (1 - Uav) * i_eff / C - v / (R * C)

    # enforce diode-like clamp: if current is zero (or negative)
    # and derivative would push it negative, forbid it (set di_dt = 0)
    if i <= 0.0 && di_dt < 0.0  # Julia uses && for logical AND
        di_dt = 0.0
    end

    # --- End of Python Logic Translation ---

    # Update the derivative vector (in-place)
    # du[1] corresponds to di_dt
    # du[2] corresponds to dv_dt
    du[1] = di_dt
    du[2] = dv_dt

    return nothing # Standard for in-place functions
end

# 3. MAIN SIMULATION FUNCTION
# ===========================
function main()
    # Parameters
    L = 1e-3     # H
    R = 47.0     # ohms (using 47.0 to promote floats)
    C = 50e-6    # F
    Uav = 0.4    # duty ratio
    E = 12.0     # input voltage [V] (using 12.0)

    # Pack parameters into a tuple for the solver
    p = (L, R, C, Uav, E)

    # Time span (replaces np.arange for the solver)
    t_ini = 0.0
    t_stop = 0.2
    t_step = 1e-4
    tspan = (t_ini, t_stop) # Julia solvers take a start and end time

    # Initial conditions (use floats)
    # u0 is the standard name for initial state in Julia
    u0 = [0.0, 0.0]  # [i(0), v(0)]

    # --- Solve system ---
    # 1. Define the ODEProblem
    #    This packages the function, initial conditions, time span, and parameters
    println("Setting up ODE problem...")
    prob = ODEProblem(buck_boost_clamped!, u0, tspan, p)

    # 2. Solve the ODEProblem
    #    - `solve` automatically picks an efficient, adaptive solver (like RK45)
    #    - `saveat=t_step` tells the solver to save the solution
    #      at intervals of 0.0001s, just like your Python `t` vector.
    println("Solving ODE problem... (this may take a moment)")
    sol = solve(prob, saveat=t_step)
    println("Solution complete.")

    # --- Extract results ---
    # The solution object `sol` is powerful.
    # sol.t -> vector of time points
    # sol[1, :] -> vector of the 1st variable (current `i`)
    # sol[2, :] -> vector of the 2nd variable (voltage `v`)
    # Note: Julia is 1-indexed (not 0-indexed like Python)
    t = sol.t
    i = sol[1, :]
    v = sol[2, :]

    # --- Plot ---
    println("Plotting results...")
    
    # Plot 1: Inductor current
    # `plot` creates a new plot object
    p1 = plot(t, i,
        ylabel="Inductor current i(t) [A]",
        xlims=(0, 0.2),
        grid=true,
        label=false # `label=false` hides this line from the legend
    )

    # Plot 2: Capacitor voltage
    p2 = plot(t, v,
        xlabel="Time [s]",
        ylabel="Capacitor voltage v(t) [V]",
        xlims=(0, 0.2),
        grid=true,
        label=false
    )

    # Combine the plots into one figure with 2 rows, 1 column
    # String interpolation f"..." in Python is $"..." in Julia
    final_plot = plot(p1, p2, 
        layout=(2, 1), 
        suptitle="Buck-Boost Converter Dynamics (Uav = $Uav)",
        size=(1000, 500) # (width, height) in pixels
    )

    # Display the plot
    # In a script, you must explicitly `display` the final plot
    display(final_plot)

    # To save the plot to a file, uncomment the line below:
    # savefig(final_plot, "buck_boost_julia.png")
end


# 4. RUN THE SCRIPT
# =================
main()
