using JuMP
using Gurobi
import MathOptInterface as MOI

struct Bus
    id::Int
    p_demand::Float64  #active demand, MW
    q_demand::Float64  #reactive demand, MVAr
end

struct Branch
    from_bus::Int
    to_bus::Int
    r::Float64     #resistance, per unit
    x::Float64     #reactance, per unit
    p_limit_pu::Float64  #active power limit, pu
end

struct PowerPlant
    name::String
    bus::Int
    p_max::Float64
    q_min::Float64
    q_max::Float64
    cost::Float64
end

buses = [
    Bus(1,  0.0,  0.0),
    Bus(2, 20.0, 10.0),
    Bus(3, 45.0, 15.0),
    Bus(4, 40.0,  5.0),
    Bus(5, 60.0, 10.0),
]

branches = [
    Branch(1, 2, 0.02, 0.06, 0.8),
    Branch(1, 3, 0.08, 0.24, 0.3),
    Branch(2, 3, 0.06, 0.25, 0.2),
    Branch(2, 4, 0.06, 0.18, 0.2),
    Branch(2, 5, 0.04, 0.12, 0.6),
    Branch(3, 4, 0.01, 0.03, 0.1),
    Branch(4, 5, 0.08, 0.24, 0.1),
]

plants = [
    PowerPlant("Gen 2", 2, 200.0, -200.0, 200.0, 20.0),
    PowerPlant("Gen 3", 3, 200.0, -200.0, 200.0, 20.0),
    PowerPlant("Gen 4", 4, 200.0, -200.0, 200.0, 20.0),
    PowerPlant("Gen 5", 5, 200.0, -200.0, 200.0, 20.0),
]

function solve_bus_market(plants, buses, branches; baseMVA = 100.0, v_min = 0.90, v_max = 1.10)
    model = Model(Gurobi.Optimizer)
    set_silent(model)
    set_optimizer_attribute(model, "QCPDual", 1)

    # Tighter QCP convergence
    set_optimizer_attribute(model, "BarQCPConvTol", 1e-9)

    # More care with numerical calculations
    set_optimizer_attribute(model, "NumericFocus", 2)

    I = eachindex(plants)
    V = [bus.id for bus in buses]
    E = eachindex(branches)

    @assert length(unique(V)) == length(V) "Bus IDs must be unique."
    @assert all(
        branch.from_bus in V && branch.to_bus in V
        for branch in branches
    ) "Every branch endpoint must correspond to a bus."
    @assert all(
        branch.r >= 0 &&
        branch.x > 0 &&
        branch.p_limit_pu > 0
        for branch in branches
    ) "Branch parameters must be valid."

    #converting to per unit
    p_demand_pu = Dict(
        bus.id => bus.p_demand / baseMVA
        for bus in buses
    )

    q_demand_pu = Dict(
        bus.id => bus.q_demand / baseMVA
        for bus in buses
    )

    # Variables
    @variable(model, 0 <= p_generation[i in I] <= plants[i].p_max / baseMVA)
    @variable(model, plants[i].q_min / baseMVA <= q_generation[i in I] <= plants[i].q_max / baseMVA)

    #voltage variables are squared so limits are squared
    @variable(model, v_min^2 <= voltage_sq[v in V] <= v_max^2)
    @variable(model, current_sq[e in E] >= 0)
    @variable(model, active_flow[e in E])
    @variable(model, reactive_flow[e in E])

    # Fix voltage magnitude at the reference bus
    reference_bus = V[1]
    @constraint(model, voltage_sq[reference_bus] == 1.06^2)

    #voltage change across branches (1a)
    @constraint(model, [e in E], voltage_sq[branches[e].to_bus] == voltage_sq[branches[e].from_bus] -
        (2 * (branches[e].r * active_flow[e] + branches[e].x * reactive_flow[e])) + 
        (branches[e].r^2 + branches[e].x^2) * current_sq[e]
    )

    #Power current relationship - relaxed with inequality (1d)
    @constraint(model, [e in E], active_flow[e]^2 + reactive_flow[e]^2 <= 
        voltage_sq[branches[e].from_bus] * current_sq[e]
    )

    # sending-end active-power limit
    @constraint(model, [e in E],
        -branches[e].p_limit_pu <=
        active_flow[e] <=
        branches[e].p_limit_pu
    )

    # receiving-end active-power limit
    @constraint(model, [e in E],
        -branches[e].p_limit_pu <=
        active_flow[e] - branches[e].r * current_sq[e] <=
        branches[e].p_limit_pu
    )
    #------------------------------------------------------------------------
    #branch flow model 
    p_balance_expr = Dict(
        v => AffExpr(0.0)
        for v in V
    )

    q_balance_expr = Dict(
        v => AffExpr(0.0)
        for v in V
    )

    for i in I
        plant_bus = plants[i].bus

        add_to_expression!(
            p_balance_expr[plant_bus],
            1.0,
            p_generation[i]
        )

        add_to_expression!(
            q_balance_expr[plant_bus],
            1.0,
            q_generation[i]
        )
    end


    for e in E
        branch = branches[e]

        from_bus = branch.from_bus
        to_bus = branch.to_bus

        # Power leaves the from-bus
        add_to_expression!(
            p_balance_expr[from_bus],
            -1.0,
            active_flow[e]
        )

        add_to_expression!(
            q_balance_expr[from_bus],
            -1.0,
            reactive_flow[e]
        )

        # Active power arrives at the to-bus:
        # P_ij - r_ij * J_ij
        add_to_expression!(
            p_balance_expr[to_bus],
            1.0,
            active_flow[e]
        )

        add_to_expression!(
            p_balance_expr[to_bus],
            -branch.r,
            current_sq[e]
        )

        # Reactive power arrives at the to-bus:
        # Q_ij - x_ij * J_ij
        add_to_expression!(
            q_balance_expr[to_bus],
            1.0,
            reactive_flow[e]
        )

        add_to_expression!(
            q_balance_expr[to_bus],
            -branch.x,
            current_sq[e]
        )
    end

    active_balance = Dict{Int, ConstraintRef}()
    reactive_balance = Dict{Int, ConstraintRef}()

    #equating demands to the power
    for v in V
        active_balance[v] = @constraint(
            model,
            p_balance_expr[v] == p_demand_pu[v]
        )

        reactive_balance[v] = @constraint(
            model,
            q_balance_expr[v] == q_demand_pu[v]
        )
    end
    #------------------------------------------------------------------------
    #minimize the cost
    @objective(model, Min, 
        sum(plants[i].cost * baseMVA * p_generation[i] for i in I)
    )

    optimize!(model)

    status = termination_status(model)

    if status != MOI.OPTIMAL
        error("Model did not solve to optimality. Status: $status")
    end

    # Physical-unit outputs
    p_generation_values =
        Dict(i => baseMVA * value(p_generation[i]) for i in I)

    q_generation_values =
        Dict(i => baseMVA * value(q_generation[i]) for i in I)

    voltage_values =
        Dict(v => sqrt(value(voltage_sq[v])) for v in V)

    # Raw per-unit values used for post-processing
    voltage_sq_values =
        Dict(v => value(voltage_sq[v]) for v in V)

    current_sq_values =
        Dict(e => value(current_sq[e]) for e in E)

    active_flow_pu_values =
        Dict(e => value(active_flow[e]) for e in E)

    reactive_flow_pu_values =
        Dict(e => value(reactive_flow[e]) for e in E)

    branch_values = Dict{Int, Any}()

    for e in E
        branch = branches[e]

        P = value(active_flow[e])
        Q = value(reactive_flow[e])
        J = value(current_sq[e])

        P_receive = P - branch.r * J
        Q_receive = Q - branch.x * J

        branch_values[e] = (
            from_bus = branch.from_bus,
            to_bus = branch.to_bus,

            p_send_mw = baseMVA * P,
            q_send_mvar = baseMVA * Q,

            p_receive_mw = baseMVA * P_receive,
            q_receive_mvar = baseMVA * Q_receive,

            active_loss_mw = baseMVA * branch.r * J,
            reactive_loss_mvar = baseMVA * branch.x * J,

            p_limit_mw = baseMVA * branch.p_limit_pu,

            sending_loading_percent =
                100 * abs(P) / branch.p_limit_pu,

            receiving_loading_percent =
                100 * abs(P_receive) / branch.p_limit_pu
        )
    end

    price_values = Dict(v => -shadow_price(active_balance[v]) / baseMVA for v in V)
    return (
        p_generation_mw = p_generation_values,
        q_generation_mvar = q_generation_values,

        voltage_pu = voltage_values,
        voltage_sq_pu = voltage_sq_values,

        current_sq_pu = current_sq_values,
        active_flow_pu = active_flow_pu_values,
        reactive_flow_pu = reactive_flow_pu_values,

        branches = branch_values,
        prices = price_values,
        objective = objective_value(model)
    )

end

result = solve_bus_market(plants, buses, branches)

function check_angle_recovery(result, buses, branches; conic_tol = 1e-6, angle_tol = 1e-5)

    V = [bus.id for bus in buses]
    E = eachindex(branches)

    # ---------------------------------------------------------
    # 1. Implied branch angle differences + conic gaps
    # ---------------------------------------------------------

    beta = Dict{Int, Float64}()
    conic_gap = Dict{Int, Float64}()

    for e in E
        branch = branches[e]

        i = branch.from_bus

        P = result.active_flow_pu[e]
        Q = result.reactive_flow_pu[e]
        J = result.current_sq_pu[e]
        v_i = result.voltage_sq_pu[i]

        real_part =
            v_i - branch.r * P - branch.x * Q

        imag_part =
            branch.x * P - branch.r * Q

        # beta_ij = theta_i - theta_j
        beta[e] = atan(imag_part, real_part)

        # Should be zero when SOCP relaxation is exact
        conic_gap[e] =
            v_i * J - (P^2 + Q^2)
    end

    # ---------------------------------------------------------
    # 2. Build undirected graph
    # ---------------------------------------------------------

    adjacency = Dict(
        v => Tuple{Int, Int}[]
        for v in V
    )

    for e in E
        branch = branches[e]

        push!(
            adjacency[branch.from_bus],
            (branch.to_bus, e)
        )

        push!(
            adjacency[branch.to_bus],
            (branch.from_bus, e)
        )
    end

    # ---------------------------------------------------------
    # 3. Build spanning tree + recover bus angles
    # ---------------------------------------------------------

    root = V[1]

    theta = Dict{Int, Float64}(root => 0.0)
    visited = Set([root])
    tree_edges = Set{Int}()

    stack = [root]

    while !isempty(stack)
        u = pop!(stack)

        for (v, e) in adjacency[u]

            if v in visited
                continue
            end

            branch = branches[e]

            if branch.from_bus == u
                theta[v] = theta[u] - beta[e]
            else
                theta[v] = theta[u] + beta[e]
            end

            push!(visited, v)
            push!(tree_edges, e)
            push!(stack, v)
        end
    end

    if length(visited) != length(V)
        error("Network is disconnected.")
    end

    # ---------------------------------------------------------
    # 4. Check non-tree edges / fundamental cycles
    # ---------------------------------------------------------

    wrap_angle(x) = atan(sin(x), cos(x))

    cycle_residual = Dict{Int, Float64}()

    for e in E

        if e in tree_edges
            continue
        end

        branch = branches[e]

        recovered_difference =
            theta[branch.from_bus] -
            theta[branch.to_bus]

        cycle_residual[e] =
            wrap_angle(
                recovered_difference - beta[e]
            )
    end

    # ---------------------------------------------------------
    # 5. Exactness checks
    # ---------------------------------------------------------

    conic_exact = all(
        abs(gap) <= conic_tol
        for gap in values(conic_gap)
    )

    angle_exact = all(
        abs(residual) <= angle_tol
        for residual in values(cycle_residual)
    )

    return (
        beta_deg =
            Dict(e => rad2deg(beta[e]) for e in E),

        theta_deg =
            Dict(v => rad2deg(theta[v]) for v in V),

        conic_gap = conic_gap,

        cycle_residual_deg =
            Dict(
                e => rad2deg(residual)
                for (e, residual) in cycle_residual
            ),

        tree_edges = tree_edges,

        conic_exact = conic_exact,
        angle_recovery_exact = angle_exact,

        ac_recoverable =
            conic_exact && angle_exact
    )
end

angle_check = check_angle_recovery(result, buses, branches)

println("\nActive generation, MW:")
println(result.p_generation_mw)

println("\nReactive generation, MVAr:")
println(result.q_generation_mvar)

println("\nVoltage magnitude, p.u.:")
println(result.voltage_pu)

println("\nSquared current, p.u.:")
println(result.current_sq_pu)

println("\nBranches:")
for (e, values) in result.branches
    println("Branch $e: $values")
end

println("\nActive-power prices, \$/MWh:")
println(result.prices)

println("\nObjective:")
println(result.objective)

println("\nRecovered bus angles, degrees:")
println(angle_check.theta_deg)

println("\nCycle residuals, degrees:")
println(angle_check.cycle_residual_deg)

println("\nConic gaps:")
println(angle_check.conic_gap)

println("\nConic relaxation exact:")
println(angle_check.conic_exact)

println("\nAngle recovery exact:")
println(angle_check.angle_recovery_exact)

println("\nAC solution recoverable:")
println(angle_check.ac_recoverable)