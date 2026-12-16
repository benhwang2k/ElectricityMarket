include(joinpath(@__DIR__, "marketclear.jl"))   # old file did `using .Market` without include
using .Market
using CSV, DataFrames, Random, JSON

const DATA_DIR = joinpath(@__DIR__, "data")      # no more paths relative to where you launched Julia

#loading in data
function load_plants(path = joinpath(DATA_DIR, "plants.csv"))
  plants_df = CSV.read(path, DataFrame)
  plants = Market.PowerPlant[]
  for i in eachindex(plants_df.name)
    init_commit = 0
    if (plants_df.init_status[i] > 0)
      init_commit = 1
    end

    block_fracs = [
      plants_df.block1_frac[i],
      plants_df.block2_frac[i],
      plants_df.block3_frac[i],
    ]

    block_costs = [
      plants_df.block1_cost[i],
      plants_df.block2_cost[i],
      plants_df.block3_cost[i],
    ]

    if !isapprox(sum(block_fracs), 1.0; atol=1e-6)
      error("Block fractions for $(plants_df.name[i]) must sum to 1.")
    end

    push!(plants, Market.PowerPlant(
      plants_df.name[i],
      plants_df.bus[i],
      plants_df.capacity[i],
      plants_df.min_output[i],
      plants_df.q_max[i],
      plants_df.q_min[i],
      plants_df.no_load_cost[i],
      plants_df.startup_cost[i],
      plants_df.shutdown_cost[i],
      plants_df.ramp_up[i],
      plants_df.ramp_down[i],
      init_commit,
      plants_df.init_status[i],
      plants_df.init_gen[i],
      block_fracs,
      block_costs,
      plants_df.bid[i],
      plants_df.state_of_charge[i],
      plants_df.soc_max[i],
      plants_df.renewable_cost[i])
    )
  end
  return plants
end

function load_buses(path = joinpath(DATA_DIR, "buses.csv"))
  buses_df = CSV.read(path, DataFrame)
  buses = Market.Bus[]
  for bus_id in sort(unique(buses_df.bus_id))
    rows = sort(filter(row -> row.bus_id == bus_id, buses_df),:hour)
    push!(buses, Market.Bus(
      bus_id,
      Float64.(rows.p_demand),
      Float64.(rows.q_demand)
    ))
  end
  return buses
end

function load_branches(path = joinpath(DATA_DIR, "branches.csv"))
  branches_df = CSV.read(path, DataFrame)
  branches = Market.Branch[]
  for i in eachindex(branches_df.r)
    push!(branches, Market.Branch(
      branches_df.from_bus[i],
      branches_df.to_bus[i],
      branches_df.r[i],
      branches_df.x[i],
      branches_df.s_limit_pu[i]
    ))
  end
  return branches
end

# clean_vpp-style solar: hourly MWh -> daily totals -> min-max scaled to [0, 1]
function load_solar(path = joinpath(DATA_DIR, "solar_data.json"))
  raw = JSON.parsefile(path)
  hourly = [parse(Float64, r["value"]) for r in raw if r["value"] !== nothing]

  n_days = length(hourly) ÷ 24                                   # whole days only
  daily = vec(sum(reshape(hourly[1:24*n_days], 24, n_days), dims = 1))

  daily = daily .- minimum(daily)                                # scale to [0, 1]
  daily = daily ./ maximum(daily)
  return (daily = daily, mean = sum(daily) / length(daily))
end

#random solar input draw
function sample_inflow(solar, plants, rng; scale = 0.5)
  s = rand(rng, solar.daily) - solar.mean        # roughly in [-0.5, 0.5]
  return [s * scale * p.soc_max for p in plants] # use scale to adjust to liking
end

struct MarketState
  prices::Matrix{Float64}    # bus × hour, from last clearing
  gen::Matrix{Float64}       # plant × hour
  commit::Matrix{Int}        # plant × hour
end

#allows for flexible bids / coming up with a bid policy
function set_bids!(plants, bids::AbstractVector{<:Real})
  if length(bids) != length(plants)
    error("need one bid per plant")
  end

  for i in eachindex(plants)
    plants[i].bid = bids[i]
  end
  return plants
end

function clear_market(plants, buses, branches)
  # solve
  results = Market.solve_market(plants, buses, branches)
  
  if results === nothing
    println("market solve failed")
    return nothing
  end

  g = results.p_generation_mw
  commitment = results.commitment

  V = [bus.id for bus in buses]
  H = eachindex(buses[1].p_demand)

  price = [
      results.active_price[(v, h)]
      for v in V, h in H
  ]
  state = MarketState(price, g, commitment)
  return results, state
end

# Retry wrapper: ~1.5% of solves hit a Gurobi NUMERICAL_ERROR that depends on the
# exact numbers. Nudging SoC down by a negligible amount and re-solving fixes it.
function clear_market_retry(plants, buses, branches; tries = 3, nudge = 1e-4)
  out = clear_market(plants, buses, branches)
  k = 0
  while out === nothing && k < tries
    k += 1
    for p in plants
      p.state_of_charge = max(p.state_of_charge - nudge, 0.0)   # down, so never above soc_max
    end
    out = clear_market(plants, buses, branches)
  end
  return out
end

function compute_profit(plants, i, results, state)
  plant = plants[i]
  revenue = 0.0
  cost = 0.0

  for h in axes(state.gen, 2) #hours indexing
    revenue += state.prices[plant.bus, h] * state.gen[i, h]
    
    for b in eachindex(plant.block_costs)
      cost += results.block_generation_mw[i, h, b] * plant.block_costs[b]
    end
    #renew cost
    cost += results.renewable_generation_mw[i, h] * plant.renewable_cost
    # fixed costs
    cost += plant.no_load_cost  * state.commit[i, h]
    cost += plant.startup_cost  * results.startup[i, h]
    cost += plant.shutdown_cost * results.shutdown[i, h]
  end

  

  return revenue - cost
end

compute_all_profits(plants, results, state) =
  [compute_profit(plants, i, results, state) for i in eachindex(plants)]

function update_plants!(plants, results)
  #state is a scalar which is the capacity
  
  for i in eachindex(plants)
    used = sum(results.renewable_generation_mw[i, :])
    plants[i].state_of_charge = max(plants[i].state_of_charge - used, 0.0)
  end
  return plants
end

#update rule for how much energy each plant gets
function update_exogenous!(plants, inflow::AbstractVector{<:Real})
  length(inflow) == length(plants) || error("need one inflow per plant")
  for i in eachindex(plants)
    plants[i].state_of_charge = clamp(plants[i].state_of_charge + inflow[i], 0.0, plants[i].soc_max)
  end
  return plants
end
get_soc(plants) = [p.state_of_charge for p in plants]

function step!(plants, buses, branches, bids, agent, inflow)
  set_bids!(plants, bids)

  out = clear_market_retry(plants, buses, branches)
  out === nothing && error("market solve failed")
  results, outcome = out

  reward = compute_profit(plants, agent, results, outcome)
  update_plants!(plants, results)
  update_exogenous!(plants, inflow)

  return get_soc(plants), reward, outcome, results
end
#action is also a scalar which is the bid

#when updating, have everything reinitialize, only the state (capacity) should stay between market
#set up state of charge variable and state of charge cost, generators should use this before turning on cuz its cheaper
#should calculate renewable generation based on the dataset, add on at each new market

#make set_socs!
#be able to set the x0 (socs) in the simulate function
function simulate(policy, n_steps; agent = 3, inflows = nothing)
  plants, buses, branches = load_plants(), load_buses(), load_branches()
  n = length(plants)
  socs = [get_soc(plants)]
  rewards = Float64[]

  for t in 1:n_steps
    bids = policy(socs[end])
    inflow = inflows === nothing ? zeros(n) : inflows[t]
    soc, r, _, _ = step!(plants, buses, branches, bids, agent, inflow)
    push!(socs, soc)
    push!(rewards, r)
  end

  return socs, rewards

end


#sample from a uniform distribution??
#take all days, and scale + avg over the days of the year check clean_vpp

#-----------------------------------------------------------------------------------
# Transition interface: set agent SoC -> clear one market -> return new agent SoC
#-----------------------------------------------------------------------------------

# Load everything once; reuse across many transition calls
make_env() = (plants = load_plants(), buses = load_buses(),
              branches = load_branches(), solar = load_solar())

# x      : agent's soc as a fraction of its battery, in [0, 1]
# returns: agent's soc after one market + one random solar draw, in [0, 1]
function transition(x, env, rng; agent = 3, bids = ones(length(env.plants)), scale = 0.5)
  plants = deepcopy(env.plants)            # fresh copy: calls never affect each other

  # state = agent's soc only; other plants' socs are random each call
  for i in eachindex(plants)
    if i == agent
      plants[i].state_of_charge = x * plants[i].soc_max
    else
      plants[i].state_of_charge = rand(rng) * plants[i].soc_max
    end
  end

  inflow = sample_inflow(env.solar, plants, rng; scale = scale)
  soc, reward, _, _ = step!(plants, env.buses, env.branches, bids, agent, inflow)

  return soc[agent] / plants[agent].soc_max, reward
end