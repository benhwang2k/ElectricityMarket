#=
# This file will implement Pasch-Hasudorff
# regularization of the PWMlinear functions
# from the module .Func
#
# I'm starting with only 1 dimensional
# functions.
#
=#


using .Func
using QuadGK

#=
# This will be a cone in 1-norm starting
# at point (x,y) with slope l
=#
struct Cone_1
    x::Vector{Float64}
    y::Float64
    l::Float64
end
#eval
function (c::Cone_1)(x::Vector{Float64})
    return c.y - c.l*abs(x[1] - c.x[1])
end

#=
# This is a 1-Dimensional Regularlized Function. 2D not supported yet
=#
mutable struct RegularFunction
    l::Float64
    ys::Dict{Vector{Float64}, Float64}
    slopes::Dict{Vector{Float64}, Float64}
    xs::Vector{Vector{Float64}}
    function RegularFunction(grid::Vector{Float64}, f)
	xs = [[x] for x in grid] 
	ys = Dict{Vector{Float64}, Float64}()
	slopes = Dict{Vector{Float64}, Float64}()
	for x in xs
	    ys[x] = f(x[1])
	end
	for i in 1:length(xs)-1
	    slopes[xs[i]] = (ys[xs[i+1]] - ys[xs[i]]) / (xs[i+1][1] - xs[i][1])
	end
	l = maximum([abs(v) for v in values(slopes)])
	new(l,ys,slopes,xs)
    end
end

struct DiscontFunction
    pieces::Dict{Vector{Float64}, MultiLinearFunction}
end



#=
# Evaluate a regular function  
=#
function (f::RegularFunction)(x::Vector{Float64})
    if length(x) > 1
	@error "cannot handle dimension > 1" length(x)
    end
    il = 1
    iu = length(f.xs)
    while iu - il > 1
	xind = Int(floor((iu - il) / 2) + il)
	if f.xs[xind] < x
	    il = xind
	else 
	    iu = xind
	end
    end
    xl = f.xs[il]
    xu = f.xs[iu]
    y = zeros(length(x))
    for d in 1:length(x)
	t = (x[d] - xl[d]) / (xu[d] - xl[d])
	y[d] = t*(f.ys[xu][d]) + (1-t)*(f.ys[xl][d])
    end
    return sum(y)
end

#=
# Calculate the partial of l-regularized f wrt l as a function of x
=#
function partial_l(f::RegularFunction, l::Float64)
    r = deepcopy(f)
    regularize!(r, l)
    
    pieces = Dict{Vector{Float64}, Func.MultiLinearFunction}()
    for i in 1:length(r.xs)-1
	x = r.xs[i]
	xnext = r.xs[i + 1] 
	if r.slopes[x] == l
	    # there is a peak at xnext
	    pieces[x] = Func.MultiLinearFunction(x, xnext, 
				     Dict([x => abs(xnext[1] - x[1]), xnext => 0.0]))
	elseif r.slopes[x] == -l
	    # there is a peak at x
	    pieces[x] = Func.MultiLinearFunction(x, xnext, 
				     Dict([x => 0.0, xnext => abs(xnext[1] - x[1])]))
	else 
	    # this piece has zero derv 
	    pieces[x] = Func.MultiLinearFunction(x, xnext, Dict([x => 0.0, xnext => 0.0]))
	end
    end
    return DiscontFunction(pieces)
end

function integrate(f::DiscontFunction)
    keylist = collect(keys(f.pieces))
    l = length(keylist)
    n = nworkers()
    split = [round(Int, (l*i/n)) for i in 0:n]
    chunks = [keylist[split[k] + 1 : split[k+1]] for k in 1:n] 
    if nworkers() > 1
	totals = pmap(chunks) do c
	    total = 0
	    for k in c 
		total += Func.integrate(f.pieces[k])
	    end
	    total 
	end
    else
	totals = [0.0]
	for k in keylist
	    totals[1] += Func.integrate(f.pieces[k])
	end
    end
    return sum(totals) 
end


function plot(f::DiscontFunction)
    keylist = sort(collect(keys(f.pieces)))
    xs = []
    ys = []
    for k in keylist
	p = f.pieces[k]
	append!(xs, [p.x1[1], p.x2[1]])
	append!(ys, [p.y[p.x1], p.y[p.x2]])
    end
    return xs, ys
end


function integrate(f::RegularFunction, p::PWMLinearFunction)
    # Construct the intersection grid
    xp = Func.getGrid(p)[1]
    append!(xp, [x[1] for x in f.xs])
    
    grid = sort(unique([x for x in xp]))
    
    integral = 0.0
	
    if nworkers() > 1
	l = length(grid) - 1
	n = nworkers()
	split = [round(Int, (l*i/n)) for i in 0:n]
	chunks = [split[k] + 1 : split[k+1] for k in 1:n] 
	totals = @showprogress pmap(chunks) do c
	    total = 0
	    for k in c 
		x1 = grid[k]
		x2 = grid[k+1]
		dx = x2[1] - x1[1]

		y = f([x1])
		m = (f([x2]) - f([x1]) ) / dx

		z = p([x1])
		h = (p([x2]) - p([x1]) ) / dx

		total += (y*z)*dx + (y*h + z*m)*(dx^2)/2.0 + (m*h*dx^3)/3
	    end
	    total 
	end
	integral = sum(totals)
    else
	for i in 1:length(grid)-1
	    x1 = grid[i]
	    x2 = grid[i+1]
	    dx = x2 - x1

	    y = f([x1])
	    m = (f([x2]) - f([x1]) ) / dx

	    z = p([x1])
	    h = (p([x2]) - p([x1]) ) / dx

	    integral += (y*z)*dx + (y*h + z*m)*(dx^2)/2.0 + (m*h*dx^3)/3
	end
    end
    return integral
end


#=
# convert a PWMLinearFunction into a regularized funtion (1-D irregular pw linear)
=#
function get_regularized(f::PWMLinearFunction)
    xs = Vector(sort(collect(keys(f.pieces))))
    dimf = length(xs[1])   # number of coordinates in each point

    # Check that dimensions are ok:
    if dimf != 1 
	@error "Cannot handle higher dimensions"
    end
    
    ys = Dict{Vector{Float64}, Float64}()
    slopes = Dict{Vector{Float64}, Float64}()
    xlast = f.pieces[xs[end]].x2
    ys[xlast] = f(xlast)
    lam = 0
    for (i,x) in enumerate(xs)
	ys[x] = f(x)
	slopes[x] = i >= length(xs) ? (f(xlast) - ys[x])/(xlast[1]-x[1]) : (f(xs[i + 1]) - ys[x]) / (xs[i+1][1] - x[1])
	if abs(slopes[x]) > lam
	    lam = abs(slopes[x])
	end
    end
    append!(xs, [xlast])

    return RegularFunction(lam, ys, slopes, xs)
end

#=
# insertect the regular function with the cone -- go in the positive or negative direction 
# note:: f must have a sorted x list 'xs' 
# note:: i is the starting index is a good places to start looking
# 	output: xint --- point of intersction
# 	output: yint --- value of the cone at the point xint
=#
function intersect(f::RegularFunction, cone::Cone_1, direction = -1, i=1)
	j = i 
	x = f.xs[j] 
	y = cone(x)

	# check if the next point to check is inbounds
	j += direction
	inbounds = (j > 0) && (j <= length(f.xs)) 
	while y >= f(x) && inbounds
	    x = f.xs[j] 
	    y = cone(x) 
	    j += direction
	    inbounds = (j > 0) && (j <= length(f.xs)) 
	end
	# now j is the index ahead	
	if !(inbounds)
	    return x, y
	end
	# Now y (of the cone) is < f(x)
	# find the intesection which is between x and f.xs[j - 2* direction]
	f1 = f.ys[x]
	f2 = f.ys[f.xs[j - 2*direction]]
	y1 = y
	y2 = cone(f.xs[j - 2*direction]) 
	dx = x[1] - f.xs[j - 2*direction][1]
	mf = (f1 - f2) / dx
	my = (y1 - y2) / dx
	xint = f.xs[j - 2*direction] + [(y2 - f2)/(mf - my)]
	yint = cone(xint)
	return xint, yint
end

#=
# recursive function
# return a regularized version of f with slope lam, evaluating left to right starting at index i and going right (positive)
#
# 	output: newf --- RegularFunction
# 	output: difference of the integral of the new function and the old
=#
function regularize_helper!(f::RegularFunction, lam::Float64, i::Int64)
    @debug "i = " i
    if lam > f.l || i >= length(f.xs)
	return 0 
    end
    x = f.xs[i]
    sl = f.slopes[x]
    while abs(sl) <= lam && i < (length(f.xs) - 1)
	x = f.xs[i+1]
	sl = f.slopes[x]
	i += 1
    end
    integral_diff = 0.0

    # the slope of the next seg is greater than lam -- let's regularize
    if sl > 0
	# This meas we intersect w left portion (in negative direction)
	# Define the L1 cone	
	cone = Cone_1(f.xs[i+1], f(f.xs[i+1]), lam) 
	# Find the unique intersection in the negative direction
	xint, yint = intersect(f, cone, -1, i)
	
	# Next step is to take the pointwise max:
	# IE replace the points in f with the cone by removing them
	# and addint the intersction point
	# -- Also keep track of the difference in integral
	
	xprev = f.xs[i+1] 	# used to calculate integral
	yprev = f(f.xs[i+1])

	while  i >= 1 && f.xs[i] >= xint 
	    # integrate the difference between cone and f
	    xnext = f.xs[i]
	    ynext = f(xnext)

	    diff_prev = cone(xprev) - yprev
	    diff_next = cone(xnext) - ynext
	    integral_diff += ((diff_prev + diff_next)/2) * abs(xnext[1]-xprev[1])
	    xprev = xnext
	    yprev = ynext

	    # remove xs[i] from f
	    delete!(f.ys, f.xs[i])
	    delete!(f.slopes, f.xs[i])
	    deleteat!(f.xs, i)
	    i -= 1
	end
	# integrate the difference between cone and f
	xnext = xint
	ynext = yint 

	diff_prev = cone(xprev) - yprev
	diff_next = cone(xnext) - ynext
	integral_diff += ((diff_prev + diff_next)/2) * abs(xnext[1]-xprev[1])
	
	# add xint, yint and corresponding slope lam to f
	insert!(f.xs, i + 1, xint)
	f.ys[xint] = yint
	f.slopes[xint] = lam
    else
	# This mean we intersect w right portion
	# Define the L1 cone	
	cone = Cone_1(f.xs[i], f(f.xs[i]), lam) 
	# Find the unique intersection in the positive direction
	xint, yint = intersect(f, cone, 1, i+1)
	# Next step is to take the pointwise max:
	# IE replace the points in f with the cone by removing them
	# and addint the intersction point
	# -- Also keep track of the difference in integral
	
	xprev = f.xs[i] 	# used to calculate integral
	yprev = f(f.xs[i])

	while  i <= length(f.xs)-1 && f.xs[i + 1] <= xint 
	    # integrate the difference between cone and f
	    xnext = f.xs[i+1]
	    ynext = f(xnext)

	    diff_prev = cone(xprev) - yprev
	    diff_next = cone(xnext) - ynext
	    integral_diff += ((diff_prev + diff_next)/2) * abs(xnext[1]-xprev[1])
	    xprev = xnext
	    yprev = ynext

	    # remove xs[i] from f
	    delete!(f.ys, f.xs[i+1])
	    delete!(f.slopes, f.xs[i+1])
	    deleteat!(f.xs, i+1)
	end
	# integrate the difference between cone and f
	xnext = xint
	ynext = yint 

	diff_prev = cone(xprev) - yprev
	diff_next = cone(xnext) - ynext
	integral_diff += ((diff_prev + diff_next)/2) * abs(xnext[1]-xprev[1])
	
	# add xint, yint and corresponding slope lam to f
	insert!(f.xs, i + 1, xint)
	f.ys[xint] = yint
	f.slopes[f.xs[i]] = -lam
	if i < (length(f.xs) - 2)
	    f.slopes[xint] = (f(f.xs[i+2]) - f(xint))/(f.xs[i+2][1] - xint[1])
	end
    end
    
    f.l = maximum([abs(v) for v in values(f.slopes)])
    	
    return integral_diff + regularize_helper!(f, lam, i+1)  

end


#=
# return a regularized version of f with slope lam, evaluating left to right starting at index i and going right (positive)
#

# 	output: difference integral of the new function and the old
=#
function regularize!(f::RegularFunction, lam::Float64)
    sort!(f.xs)
    return regularize_helper!(f, lam, 1)  
end








    

