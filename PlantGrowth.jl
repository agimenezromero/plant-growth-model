using Distances

# Define the Plant struct
mutable struct Plant
    id::Int
    x::Float64
    y::Float64
    r::Float64
    r_max::Float64
    α::Float64
    σ::Float64
    ε::Float64
    R::Float64
    R_max::Float64
end

# Define field
mutable struct Field
    resources::Array{Float64}
    coordinates::Array{Float64}
end

# Define auxiliary variables
struct AuxVars
    plant_coordinates::Array{Float64}
    distances::Array{Float64}
end

# Parameters
struct Parameters
    L::Int
    resolution::Float64
    num_plants::Int
    radius::Float64
    max_radius::Float64
    growth_rate::Float64
    max_resources::Float64
    ε::Float64
    steps::Int
end

# Calculate resources acquired by a plant in abscence of competition
@views function get_resources_no_comp(plant::Plant, field::Field, auxvars::AuxVars)

    resources = 0.0

    # Indices of plants with distance < r
    idxs = findall(auxvars.distances[plant.id, :] .< plant.r)

    distances = auxvars.distances[plant.id, :][idxs]

    demand = field.resources[idxs] .* exp.(-plant.α * distances)

    resources = sum(demand)

    return resources
end

# Initialize plants
function init_model(params::Parameters)

    field = create_field(params)

    set_field_resources!(field, params)

    plants = Plant[]

    plant_coordinates = zeros((2, params.num_plants))

    for i in 1:params.num_plants

        x = rand() * params.L
        y = rand() * params.L

        plant_coordinates[:, i] = [x, y]

        resource_demand = - log(params.ε) / params.radius

        push!(plants, Plant(i, x, y, params.radius, params.max_radius, resource_demand, params.growth_rate, params.ε, 0.0, 0.0))
    end

    # Compute distances between all plants and field coordinates
    distances = pairwise(PeriodicEuclidean([params.L, params.L]), plant_coordinates, field.coordinates) # Matrix of N_plants x N_field

    auxvars = AuxVars(plant_coordinates, distances)

    # Compute R_max for each plant
    for plant in plants
        plant.R_max = get_resources_no_comp(plant, field, auxvars)
    end

    return field, plants, auxvars
end

# create field
function create_field(params::Parameters)
    N_coords = Int((params.L / params.resolution)^2)

    coordinates = zeros((2, N_coords))

    resources = zeros(N_coords)

    for i in 1:N_coords
        x = (i % (params.L / params.resolution)) * params.resolution
        y = floor(i / (params.L / params.resolution)) * params.resolution

        coordinates[1, i] = x
        coordinates[2, i] = y
    end

    return Field(resources, coordinates)
end

# Set field resources 
@views function set_field_resources!(field::Field, params::Parameters)
    N_coords = Int((params.L / params.resolution)^2)

    field.resources = field.resources .* 0.0 .+ params.max_resources / N_coords
end

# Update plant radius based on acquired resources
function update_radius!(plant::Plant)

    coeff =  min(1, plant.R / plant.R_max)

    plant.r += plant.σ * coeff * plant.r * (1 - plant.r / plant.r_max) 

    if plant.r > plant.r_max

        plant.r = plant.r_max

    end

    # Update α parameter
    plant.α = - log(plant.ε) / plant.r

end

# Calculate resources acquired by a plant
@views function get_resources(plant::Plant, field::Field, auxvars::AuxVars)

    resources = 0.0

    # Indices of plants with distance < r
    idxs = findall(auxvars.distances[plant.id, :] .< plant.r)

    distances = auxvars.distances[plant.id, :][idxs]

    demand = field.resources[idxs] .* exp.(-plant.α * distances)

    field.resources[idxs] -= demand

    resources = sum(demand)

    return resources
end

# simulate
@views function simulate(params::Parameters)

    field, plants, auxvars = init_model(params)

    set_field_resources!(field, params)

    @inbounds for i in 1:params.steps

        # Plant growth
        for plant in plants

            plant.R = get_resources(plant, field, auxvars)

            update_radius!(plant)

        end

        # Reset field resources
        set_field_resources!(field, params)

        # Recompute R_max for each plant
        for plant in plants
            plant.R_max = get_resources_no_comp(plant, field, auxvars)
        end

    end

    return plants

end

@views function simulate_save_all(params::Parameters)

    field, plants, auxvars = init_model(params)

    set_field_resources!(field, params)

    plant_radius = zeros(params.steps, params.num_plants)

    @inbounds for i in 1:params.steps

        # Plant growth
        for plant in plants

            plant.R = get_resources(plant, field, auxvars)

            update_radius!(plant)

        end

        # Reset field resources
        set_field_resources!(field, params)

        # Recompute R_max for each plant
        for plant in plants
            plant.R_max = get_resources_no_comp(plant, field, auxvars)
        end

        # save data
        for (j, plant) in enumerate(plants)
            plant_radius[i, j] = plant.r
        end

    end

    return plant_radius

end

# simulate
@views function simulate_disturbance(params::Parameters, t_disturbance::Int, N_disturbance::Int)

    field, plants, auxvars = init_model(params)

    set_field_resources!(field, params)

    biomass_removed = 0.0

    @inbounds for i in 1:params.steps

        # Plant growth
        for plant in plants

            plant.R = get_resources(plant, field, auxvars)

            update_radius!(plant)

        end

        # Reset field resources
        set_field_resources!(field, params)

        # Hervibory pressure
        if i == t_disturbance

            for k in 1:N_disturbance
                
                # Compute removed biomass
                biomass_removed += plants[k].r^2

                # remove a plant
                plants[k].r = 0

            end

        end

        # Remove dead plants (r = 0)
        plants = filter(x -> x.r > 0, plants)

        # Recompute R_max and α for each plant
        for plant in plants
            plant.R_max = get_resources_no_comp(plant, field, auxvars)
            # plant.α = - log(plant.ε) / plant.r # No needed bc we remove the plant, need it if we just reduce plant biomass (radius)
        end

    end

    return plants, biomass_removed

end

# simulate
@views function simulate_disturbance_save_all(params::Parameters, t_disturbance::Int, N_disturbance::Int)

    field, plants, auxvars = init_model(params)

    set_field_resources!(field, params)

    plant_radius = zeros(params.steps, params.num_plants)

    biomass_removed = 0.0

    @inbounds for i in 1:params.steps

        # Plant growth
        for plant in plants

            plant.R = get_resources(plant, field, auxvars)

            update_radius!(plant)

        end

        # Reset field resources
        set_field_resources!(field, params)

        # Hervibory pressure
        if i == t_disturbance

            for k in 1:N_disturbance
                
                # Compute removed biomass
                biomass_removed += plants[k].r^2

                # remove a plant
                plants[k].r = 0

            end

        end

        # Remove dead plants (r = 0)
        plants = filter(x -> x.r > 0, plants)

        # Recompute R_max and α for each plant
        for plant in plants
            plant.R_max = get_resources_no_comp(plant, field, auxvars)
            # plant.α = - log(plant.ε) / plant.r # No needed bc we remove the plant, need it if we just reduce plant biomass (radius)
        end

        # save data
        for (j, plant) in enumerate(plants)
            plant_radius[i, j] = plant.r
        end

    end

    return plants, biomass_removed, plant_radius

end

# Get plant features
function get_plant_features(plants::Vector{Plant})
    x_coords = Float64[]
    y_coords = Float64[]
    r_values = Float64[]
    for plant in plants
        push!(x_coords, plant.x)
        push!(y_coords, plant.y)
        push!(r_values, plant.r)
    end
    return x_coords, y_coords, r_values
end