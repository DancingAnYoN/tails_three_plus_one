# Temporary experiment (not for merge): compare the baseline and the
# constraint-solved solver on identical Config values, and time the pieces of
# one constraint-solved RK4 stage.
using MMIEF, Printf

function compare(label; kw...)
    p = MMIEF.Config(; kw...)
    tb = @elapsed b = MMIEF.run_evolution(p; verbose=false)
    tc = @elapsed c = MMIEF.run_constraint_solved(p; verbose=false)
    println("\n== ", label, "  ", kw)
    @printf("  wall time: baseline %.2f s, constrained %.2f s\n", tb, tc)
    println("  same sample times: ", b.times == c.times, " (", length(c.times), " samples)")
    for (j, J) in enumerate(p.observers)
        d = maximum(abs.(b.signals[j] .- c.signals[j])); s = maximum(abs.(c.signals[j]))
        @printf("  phi(t, J=%g): max|diff| = %.3e, max|phi| = %.3e, ratio %.3e\n", J, d, s, d/s)
    end
    @printf("  f(t): max|diff| = %.3e (f_end = %.6e)\n", maximum(abs.(b.shifts .- c.shifts)), c.shifts[end])
    @printf("  M_out: max|diff| = %.3e;  ham_l2: baseline max %.3e, constrained max %.3e\n",
            maximum(abs.(b.masses_out .- c.masses_out)), maximum(b.ham_l2), maximum(c.ham_l2))
    for (k, name) in enumerate(["a", "B", "Phi", "Pi", "phi"])
        d = abs.(b.final_state[:, k] .- c.final_state[:, k])
        s = maximum(abs, c.final_state[:, k])
        @printf("  final %-3s: max|diff| = %.3e at r = %g (max|field| %.3e); without last point %.3e\n",
                name, maximum(d), b.r[argmax(d)], s, maximum(d[1:end-1]))
    end
    @printf("  horizon_preprojection max: baseline %.3e, constrained %.3e\n",
            maximum(abs, b.horizon_preprojection), maximum(abs, c.horizon_preprojection))
end

# Warm-up (compilation) so the wall times below are meaningful.
compare("warm-up"; rmax=70.0, dr=0.5, tmax=1.0)

compare("baseline quick preset"; rmax=160.0, dr=0.5, cfl=0.2, tmax=65.0, ko_strength=0.045)
compare("constrained quick preset"; rmax=180.0, dr=0.5, cfl=0.15, tmax=75.0, ko_strength=0.025)
compare("pulse crosses the outer boundary"; rmax=70.0, dr=0.5, cfl=0.15, tmax=150.0, ko_strength=0.025)
compare("finer grid"; rmax=120.0, dr=0.25, cfl=0.15, tmax=60.0, ko_strength=0.025)
try
    compare("stronger pulse 3e-3"; rmax=180.0, dr=0.5, cfl=0.15, tmax=75.0, ko_strength=0.025, pulse_amplitude=3e-3)
catch err
    println("stronger pulse failed: ", sprint(showerror, err))
end

# Cost of the pieces of one RK4 stage on the --standard grid.
p = MMIEF.Config(rmax=700.0, dr=0.25, cfl=0.15, tmax=350.0, ko_strength=0.025)
r, u = MMIEF.initial_data(p)
CS = MMIEF.ConstraintSolvedEvolution
w = CS.ConstrainedWorkspace(r)
CS.set_vacuum_balance!(p, w)
CS.project_constraints!(u, 0.0, p, r)
du = similar(u)
for _ in 1:3
    CS.constrained_rhs!(du, u, 0.0, p, w)
    MMIEF.Constraints.project_hamiltonian!(u, 0.0, p, r)
    CS.project_constraints!(u, 0.0, p, r)
end
nrep = 300
t_rhs = @elapsed for _ in 1:nrep; CS.constrained_rhs!(du, u, 0.0, p, w); end
t_ham = @elapsed for _ in 1:nrep; MMIEF.Constraints.project_hamiltonian!(u, 0.0, p, r); end
t_pc = @elapsed for _ in 1:nrep; CS.project_constraints!(u, 0.0, p, r); end
@printf("\nN = %d: constrained_rhs! %.1f µs, project_hamiltonian! %.1f µs, project_constraints! %.1f µs per call\n",
        length(r), 1e6*t_rhs/nrep, 1e6*t_ham/nrep, 1e6*t_pc/nrep)
