include(joinpath(@__DIR__, "marketclear.jl"))   # old file did `using .Market` without include
using .Market
using CSV, DataFrames, Random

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
      plants_df.bid[i])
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