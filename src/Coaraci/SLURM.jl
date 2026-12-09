# Interface of the SLURM cluster manager
struct SLURM <: ClusterType end

# Add this cluster interface to the list of cluster types
push!(cluster_types, SLURM)

# Function that identifies the type of cluster manager
is_cluster_type(::Type{SLURM}) = haskey(ENV, "SLURM_JOB_ID")

# Get the job ID
get_jobid(::Type{SLURM}) = ENV["SLURM_JOB_ID"]

# Get the list of nodes reserved for the job: returns a list of strings with node names
function get_nodelist(::Type{SLURM})
    nodelist = filter(s -> length(s) > 0, split(
        read(pipeline(`scontrol show hostnames $(ENV["SLURM_JOB_NODELIST"])`), String),
        "\n"
    ))
    return nodelist
end

# Node that runs the job script (the first node of the allocation). Releasing it terminates the job.
batch_host(::Type{SLURM}) = get(ENV, "SLURMD_NODENAME", gethostname())

# Update the job with the list of nodes currently in use. Release the nodes that are not in use anymore.
function update_job!(::Type{SLURM}, nodes_to_keep::AbstractVector{String}, ::AbstractVector{String})
    hostlist = strip(read(`scontrol show hostlist $(join(nodes_to_keep, ","))`, String))
    run(`scontrol update JobId=$(ENV["SLURM_JOB_ID"]) NodeList=$hostlist`)
    # Update the environment variables that describe the job allocation
    ENV["SLURM_JOB_NODELIST"] = hostlist
    ENV["SLURM_NODELIST"] = hostlist
    ENV["SLURM_JOB_NUM_NODES"] = string(length(nodes_to_keep))
    ENV["SLURM_NNODES"] = string(length(nodes_to_keep))
    return nothing
end

# Start the command that executes a task in a node, returning the process (without waiting for it)
run_task_on_node(::Type{SLURM}, task_run::Function, node::String, task) = run(`ssh $node $(task_run(task))`; wait=false)


