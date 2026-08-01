module Market
using JuMP, Gurobi, CSV, DataFrames, Statistics, MathOptInterface
export PowerPlant, Branch, Bus, solve_market #, get_profit

const MOI = MathOptInterface

struct Branch
    from_bus::Int
    to_bus::Int
    r::Float64     #resistance, per unit
    x::Float64     #reactance, per unit
    s_limit_pu::Float64  #apparent power limit, pu
end

struct Bus
    id::Int
    p_demand::Vector{Float64}  #active demand, MW
    q_demand::Vector{Float64}  #reactive demand, MVAr
end

mutable struct PowerPlant
    name::String
    bus::Int
    capacity::Float64 #p_max
    min_output::Float64 #p_min
    q_max::Float64
    q_min::Float64
    no_load_cost::Float64
    startup_cost::Float64
    shutdown_cost::Float64
    min_up::Int
    min_down::Int
    ramp_up::Float64
    ramp_down::Float64
    init_commit::Int
    init_status::Int
    init_gen::Float64
    block_fracs::Vector{Float64}
    block_costs::Vector{Float64}
    bid::Float64
end

function solve_market(plants, buses, branches; 
    baseMVA = 100.0, v_min = 0.9, v_max = 1.1, slack_bus = 1, slack_cost = 200.0)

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
    H = eachindex(buses[1].p_demand)

    bus_by_id = Dict(bus.id => bus for bus in buses)
    p_demand_pu = Dict(
        bus.id => bus.p_demand ./ baseMVA
        for bus in buses
    )

    q_demand_pu = Dict(
        bus.id => bus.q_demand ./ baseMVA
        for bus in buses
    )

    @assert slack_bus in V "Buses must have a slack bus."
    @assert length(unique(V)) == length(V) "Bus IDs must be unique."
    @assert all(
        branch.from_bus in V && branch.to_bus in V
        for branch in branches
    ) "Every branch endpoint must correspond to a bus."
    @assert all(
        branch.r >= 0 &&
        branch.x > 0 &&
        branch.s_limit_pu > 0
        for branch in branches
    ) "Branch parameters must be valid."
    @assert all(
        length(bus.p_demand) == length(bus.q_demand) == length(H)
        for bus in buses
    ) "All buses must have the same number of demand entries."
    @assert all(
        isapprox(sum(plant.block_fracs), 1.0; atol = 1e-8)
        for plant in plants
    ) "Each plant's block fractions must sum to one."

    #-------------------------------------------------------------------------------------
    #setting up variables
    @variable(model, p_generation[i in I, h in H] >= 0)
    @variable(model, q_generation[i in I, h in H])

    @variable(model, commitment[i in I, h in H], Bin)
    @variable(model, startup[i in I, h in H], Bin)
    @variable(model, shutdown[i in I, h in H], Bin)

    #unbounded injection at slack bus (bus 1)
    @variable(model, p_slack[h in H] >= 0)
    @variable(model, q_slack[h in H])

    #network variables
    @variable(model, v_min^2 <= voltage_sq[v in V, h in H] <= v_max^2)
    @variable(model, current_sq[e in E, h in H] >= 0)
    @variable(model, active_flow[e in E, h in H])
    @variable(model, reactive_flow[e in E, h in H])

    #setting up block generation, connect to p_generation plus capping each block
    @variable(model, block_generation[i in I, h in H, b in 1:length(plants[i].block_fracs)] >= 0)
    @constraint(model, [i in I, h in H], p_generation[i, h] == 
        sum(block_generation[i, h, b] for b in 1:length(plants[i].block_fracs)) / baseMVA
    )
    @constraint(model, [i in I, h in H, b in 1:length(plants[i].block_fracs)], 
        block_generation[i, h, b] <= plants[i].capacity * plants[i].block_fracs[b] * commitment[i, h]
    )

    #setting up the slack bus constraints
    @constraint(model, [h in H], voltage_sq[slack_bus, h] == 1.0)

    #------------------------------------------------------------------------------------------------------------
    #minimize the cost, considering startup costs and strategic bidders
    @expression(model, startup_cost,
        sum(startup[i, h] * plants[i].startup_cost for i in I for h in H))
    @expression(model, shutdown_cost,
        sum(shutdown[i, h] * plants[i].shutdown_cost for i in I for h in H))
    @expression(model, no_load_cost, 
        sum(commitment[i, h] * plants[i].no_load_cost for i in I for h in H))
    @expression(model, block_variable_cost,
	    sum(block_generation[i, h, b] * plants[i].block_costs[b] * plants[i].bid 
        for i in I for h in H for b in 1:length(plants[i].block_fracs)))
    @expression(model, slack_gen_cost,
        sum(slack_cost * baseMVA * p_slack[h] for h in H))
    @objective(model, Min, startup_cost + shutdown_cost + no_load_cost + block_variable_cost + slack_gen_cost)

    #------------------------------------------------------------------------------------------------------------
    #generator constraints

    #q_gen and p_gen bounds
    @constraint(model, [i in I, h in H], p_generation[i, h] <= plants[i].capacity / baseMVA * commitment[i, h])
    @constraint(model, [i in I, h in H], p_generation[i, h] >= plants[i].min_output / baseMVA * commitment[i, h])
    @constraint(model, [i in I, h in H], q_generation[i, h] <= plants[i].q_max / baseMVA * commitment[i, h])
    @constraint(model, [i in I, h in H], q_generation[i, h] >= plants[i].q_min / baseMVA * commitment[i, h])

    #creating startup and shutdown binary variables
    @constraint(model, [i in I], commitment[i, 1] - plants[i].init_commit == startup[i, 1] - shutdown[i, 1])
    @constraint(model, [i in I, h in H[2:end]], commitment[i, h] - commitment[i, h-1] == startup[i, h] - shutdown[i, h])

    #ramping up and down constraints on generation in pu
    @constraint(model, [i in I, h in H[2:end]], baseMVA * (p_generation[i, h] - p_generation[i, h-1]) <= plants[i].ramp_up)
    @constraint(model, [i in I, h in H[2:end]], baseMVA * (p_generation[i, h-1] - p_generation[i, h]) <= plants[i].ramp_down)

    #initial condition constraints (so we can start from any combination of market horizons)
    @constraint(model, [i in I], baseMVA * p_generation[i, 1] - plants[i].init_gen <= plants[i].ramp_up)
    @constraint(model, [i in I], plants[i].init_gen - baseMVA * p_generation[i, 1] <= plants[i].ramp_down)
    

    #minimum up and downtime constraints
    for i in I
        T = length(H)
        UT = plants[i].min_up
        G = min(T, max(0, (UT - plants[i].init_status) * plants[i].init_commit))
        # (21)
        @constraint(model, sum(1 - commitment[i, h] for h in 1:G) == 0)

        # (22)
        if max(G + 1, 2) <= T - UT + 1
            @constraint(model, [h in max(G + 1, 2):(T-UT+1)],
                sum(commitment[i, n] for n in h:(h+UT-1)) >= UT * (startup[i, h])
            )
        end

        # (23)
        if T - UT + 2 <= T
            @constraint(model, [h in (T-UT+2):T],
                sum(commitment[i, n] - (startup[i, h]) for n in h:T) >= 0
            )
        end
    end

    for i in I
        T = length(H)
        DT = plants[i].min_down
        L = min(T, max(0, (DT + plants[i].init_status) * (1 - plants[i].init_commit)))
        # (24)
        @constraint(model, sum(commitment[i, h] for h in 1:L) == 0)

        # (25)
        if max(L + 1, 2) <= T - DT + 1
            @constraint(model, [h in max(L + 1, 2):(T-DT+1)],
                sum(1 - commitment[i, n] for n in h:(h+DT-1)) >= DT * (shutdown[i, h])
            )
        end

        # (26)
        if T - DT + 2 <= T
            @constraint(model, [h in (T-DT+2):T],
                sum(1 - commitment[i, n] - (shutdown[i, h]) for n in h:T) >= 0
            )
        end
    end
    #-----------------------------------------------------------------------------------

    #network constraints

    #voltage change across branches
    @constraint(model, [e in E, h in H], voltage_sq[branches[e].to_bus, h] == voltage_sq[branches[e].from_bus, h] -
        (2 * (branches[e].r * active_flow[e, h] + branches[e].x * reactive_flow[e, h])) + 
        (branches[e].r^2 + branches[e].x^2) * current_sq[e, h]
    )

    #Power current relationship - relaxed with inequality
    @constraint(model, [e in E, h in H], active_flow[e, h]^2 + reactive_flow[e, h]^2 <= 
        voltage_sq[branches[e].from_bus, h] * current_sq[e, h]
    )

    #apparent power line limits, sending and receiving end
    # sending-end active-power limit
    @constraint(model, [e in E, h in H],
        active_flow[e, h]^2 + reactive_flow[e, h]^2 <=
        branches[e].s_limit_pu^2
    )

    # receiving-end active-power limit
    @constraint(model, [e in E, h in H],
        (active_flow[e, h] - branches[e].r * current_sq[e, h])^2 +
        (reactive_flow[e, h] - branches[e].x * current_sq[e, h])^2 <=
        branches[e].s_limit_pu^2
    )

    #------------------------------------------------------------------------------------------------
    #fufilling demand -- diff now with branch flow model
    # Branch-flow nodal balances
    p_balance_expr = Dict(
        (v, h) => AffExpr(0.0)
        for v in V, h in H
    )
    q_balance_expr = Dict(
        (v, h) => AffExpr(0.0)
        for v in V, h in H
    )

    #basically create affine expressions and build out each expression accordingly
    #generation injections
    for i in I
        plant_bus = plants[i].bus

        for h in H
            add_to_expression!(
                p_balance_expr[(plant_bus, h)],
                1.0,
                p_generation[i, h]
            )

            add_to_expression!(
                q_balance_expr[(plant_bus, h)],
                1.0,
                q_generation[i, h]
            )
        end
    end

    #slack injection for bus 1
    for h in H
        add_to_expression!(
            p_balance_expr[(slack_bus, h)],
            1.0,
            p_slack[h]
        )

        add_to_expression!(
            q_balance_expr[(slack_bus, h)],
            1.0,
            q_slack[h]
        )
    end

    #branch flows plus losses
    for e in E
        branch = branches[e]

        from_bus = branch.from_bus
        to_bus = branch.to_bus

        for h in H
            # Sending end: power leaves from_bus
            add_to_expression!(
                p_balance_expr[(from_bus, h)],
                -1.0,
                active_flow[e, h]
            )

            add_to_expression!(
                q_balance_expr[(from_bus, h)],
                -1.0,
                reactive_flow[e, h]
            )

            # Receiving end: power arrives after line losses
            add_to_expression!(
                p_balance_expr[(to_bus, h)],
                1.0,
                active_flow[e, h]
            )

            add_to_expression!(
                p_balance_expr[(to_bus, h)],
                -branch.r,
                current_sq[e, h]
            )

            add_to_expression!(
                q_balance_expr[(to_bus, h)],
                1.0,
                reactive_flow[e, h]
            )

            add_to_expression!(
                q_balance_expr[(to_bus, h)],
                -branch.x,
                current_sq[e, h]
            )
        end
    end

    #set the expressions equal to demand
    active_balance = Dict{Tuple{Int, Int}, ConstraintRef}()
    reactive_balance = Dict{Tuple{Int, Int}, ConstraintRef}()

    for v in V, h in H
        active_balance[(v, h)] = @constraint(
            model,
            p_balance_expr[(v, h)] == p_demand_pu[v][h]
        )

        reactive_balance[(v, h)] = @constraint(
            model,
            q_balance_expr[(v, h)] == q_demand_pu[v][h]
        )
    end

    #---------------------------------------------------------------------------------------
    #solve
    optimize!(model)
    
    if termination_status(model) != MOI.OPTIMAL
        println("Status: ", termination_status(model))
        return nothing
    end

    undo = fix_discrete_variables(model)

    optimize!(model)

    if termination_status(model) != MOI.OPTIMAL
        println("Fixed-binary solve status: ", termination_status(model))
        undo()
        return nothing
    end

    if !has_duals(model)
        undo()
        error("The continuous re-solve did not produce dual values.")
    end

    #-----------------------------------------------------------------------------------------
    #generator results to return

    #p and q stored in p.u. convert back to MW and MVAr
    p_gen_values = baseMVA .* value.(p_generation)
    q_gen_values = baseMVA .* value.(q_generation)

    #These are already stored in MW
    block_gen_values = value.(block_generation)
    commit_values = round.(Int, value.(commitment))
    startup_values = round.(Int, value.(startup))
    shutdown_values = round.(Int, value.(shutdown))

    #Slack-bus results
    slack_p_values = baseMVA .* value.(p_slack)
    slack_q_values = baseMVA .* value.(q_slack)

    #Voltage and branch results
    #sqrt these
    voltage_values = sqrt.(value.(voltage_sq))
    current_values = sqrt.(value.(current_sq))

    active_flow_values = baseMVA .* value.(active_flow)
    reactive_flow_values = baseMVA .* value.(reactive_flow)

    #prices at each nodef
    active_prices = Dict(
        (v, h) =>
            shadow_price(active_balance[(v, h)]) / baseMVA
        for v in V, h in H
    )

    reactive_prices = Dict(
        (v, h) =>
            shadow_price(reactive_balance[(v, h)]) / baseMVA
        for v in V, h in H
    )

    market_objective = objective_value(model)

    #NOTE - branch results not returned rn, just here for testing and maybe add in later
    branch_results = Dict{Tuple{Int, Int}, NamedTuple}()

    for e in E, h in H
        branch = branches[e]

        j_value = value(current_sq[e, h])
        p_send_pu = value(active_flow[e, h])
        q_send_pu = value(reactive_flow[e, h])

        p_receive_pu =
            p_send_pu - branch.r * j_value

        q_receive_pu =
            q_send_pu - branch.x * j_value

        branch_results[(e, h)] = (
            from_bus = branch.from_bus,
            to_bus = branch.to_bus,

            p_send_mw = baseMVA * p_send_pu,
            q_send_mvar = baseMVA * q_send_pu,

            p_receive_mw = baseMVA * p_receive_pu,
            q_receive_mvar = baseMVA * q_receive_pu,

            active_loss_mw =
                baseMVA * branch.r * j_value,

            reactive_loss_mvar =
                baseMVA * branch.x * j_value,

            sending_mva =
                baseMVA * hypot(p_send_pu, q_send_pu),

            receiving_mva =
                baseMVA * hypot(p_receive_pu, q_receive_pu),
        )
    end

    # All required values have already been copied, so restore the model afterward
    undo()

    return (
        objective = market_objective,

        p_generation_mw = p_gen_values,
        q_generation_mvar = q_gen_values,
        block_generation_mw = block_gen_values,

        commitment = commit_values,
        startup = startup_values,
        shutdown = shutdown_values,

        slack_p_mw = slack_p_values,
        slack_q_mvar = slack_q_values,

        voltage_pu = voltage_values,
        current_pu = current_values,

        active_flow_mw = active_flow_values,
        reactive_flow_mvar = reactive_flow_values,

        active_price = active_prices,
        reactive_price = reactive_prices,
    )
end


#need to calculate profits of each generator wtih what the generator itself sees?

#=
function get_profit(plant, price, block_gen, startup_values)
    profit = 0.0
    for h in H
	    #calculating profits from dual of demand constraint
	    profit += sum(price[h] - sum(block_gen[i, h, b] * plant.block_costs[b]))
	end
    return profit
end
=#
end
