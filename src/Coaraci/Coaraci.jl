module Coaraci

import ..MolSimToolkit: version
import Dates: now, format, canonicalize
using Base.Threads: @spawn, nthreads, Atomic, atomic_add!

# Functions that must be defined by the user for the custom simulation type
function task_run end
function task_finished end
function task_title end

# List of supported cluster types
abstract type ClusterType end
const cluster_types = Type{<:ClusterType}[]
#
# Interfaces for different cluster managers
#
include("./SLURM.jl")
include("./PBS.jl")
include("./CLUSTER_INTERFACE_TEST.jl")

# node data
mutable struct Node
    const name::String
    running_tasks::Int
end
name(node::Node) = node.name
import Base: ==
==(a::Node, b::Node) = a.name == b.name

# Internal Options
@kwdef mutable struct Options
    # print, or not, to stdout
    stdout::Bool = false
    # sleep before checking again for finished tasks (s)
    sleep::Float64 = 0.5
    # time to wait for the command of a task to exit after the task is found to be
    # finished, before closing its connection to the node (s)
    close_delay::Float64 = 30.0
end
const options = Options()

# The command of a task, as started by `run_task_on_node`, is a `Process` (a command 
# executed in a node) or a Julia `Task` (in the interface test).
is_running(p::Base.Process) = process_running(p)
is_running(t::Task) = !istaskdone(t)
close_command!(p::Base.Process) = kill(p)
close_command!(t::Task) = schedule(t, InterruptException(); error=true)
function check_command(p::Base.Process)
    if !success(p)
        error("command $(p.cmd) failed (exit code: $(p.exitcode), signal: $(p.termsignal))")
    end
    return nothing
end
check_command(t::Task) = (fetch(t); nothing)

#=
    wait_command!(process, task; task_finished, on_close)

Waits for the command of the task to exit. If the task is found to be finished, but its command does
not exit after `options.close_delay` seconds, the command is closed and `on_close()` is called (for example,
a process left running in the node can keep the ssh connection open, holding the node). Returns `true` if
the command was closed. If the command exits with an error, an error is thrown.

=#
function wait_command!(process, task; task_finished, on_close)
    finished_at = nothing
    while is_running(process)
        if isnothing(finished_at)
            task_finished(task) && (finished_at = time())
        elseif time() - finished_at > options.close_delay
            close_command!(process)
            on_close()
            return true
        end
        sleep(options.sleep)
    end
    check_command(process)
    return false
end

# Type to name tasks available
struct AvailableTask end

# Custom printing that does not buffer
function print_flush(io, val) 
    println(io, val); flush(io)
    options.stdout && println(val)
    return nothing
end

# Function that checks input arguments and running options
function check_input(task_list, nodelist; task_run, task_finished, task_title)
    if !hasmethod(task_run, (eltype(task_list),))
        throw(ArgumentError("Coaraci.task_run function not defined for type $(eltype(task_list))"))
    end
    if !hasmethod(task_finished, (eltype(task_list),))
        throw(ArgumentError("Coaraci.task_finished function not defined for type $(eltype(task_list))"))
    end
    if !hasmethod(task_title, (eltype(task_list),))
        throw(ArgumentError("Coaraci.task_title function not defined for type $(eltype(task_list))"))
    end
    if length(nodelist) == 0
        throw(ArgumentError("No nodes available for running simulations."))
    end
    return nothing
end

function find_cluster_type()
    i_cluster_type = findfirst(is_cluster_type, cluster_types)
    isnothing(i_cluster_type) && throw(ArgumentError("Cluster type not detected."))
    return cluster_types[i_cluster_type]
end

function simulate(
    task_list::AbstractVector; 
    logfile="coaraci.log",
    ntasks_per_node=1,
    cluster_type=find_cluster_type(),
    task_run=task_run,
    task_finished=task_finished,
    task_title=task_title,
)

    # Remove log file, if present:
    rm(logfile; force=true)

    # The following lines obtain a list of the
    # nodes that were reserved for this job. The list is put into channels, which
    # will be taken and freed as the task start and finish. 
    nodelist = Node[]
    for name in get_nodelist(cluster_type)
        push!(nodelist, Node(name, 0))
    end

    # Check if all the input arguments are correct
    check_input(task_list, nodelist; task_run, task_finished, task_title)

    # Node that runs the job script (and this process): it is never released
    host = batch_host(cluster_type)
    ihost = findfirst(n -> name(n) == host, nodelist)
    host_node = isnothing(ihost) ? nothing : nodelist[ihost]

    # Lock to control access to the list of nodes in use
    lock_nodes = ReentrantLock()

    # List of (Julia) tasks
    julia_tasks = Task[]

    # Number of tasks whose command exited without errors, but which did not finish
    # (`task_finished` returned `false`): most likely `task_finished` does not recognize
    # what the task script produces.
    ntasks_without_marker = Atomic{Int}(0)

    # Channels with available execution tasks (nodes * ntasks_per_node 
    available_tasks = Channel{AvailableTask}(length(nodelist) * ntasks_per_node)
    for _ in nodelist
        for _ in 1:ntasks_per_node
            put!(available_tasks, AvailableTask())
        end
    end

    # LOOP that runs the tasks
    open(logfile, "w") do log # open log file to write
        init_time = now()
        print_flush(log, "=============================================================")
        print_flush(log, "MolSimToolkit version: $version")
        print_flush(log, "Starting Coaraci managed submissions: $(format(init_time, "yyyy-mm-dd HH:MM:SS"))")
        print_flush(log, "=============================================================")
        print_flush(log, "Cluster type: $cluster_type")
        print_flush(log, "JOB ID: $(get_jobid(cluster_type))")
        print_flush(log, "Nodes: $(join(name.(nodelist), ", "))") # print nodelist to log
        print_flush(log, "Batch host (never released): $host")
        if isnothing(ihost)
            print_flush(log, "Batch host is not in the list of nodes: idle nodes won't be released.")
        end
        print_flush(log, "Number of tasks per node: $(ntasks_per_node)")
        print_flush(log, "-------------------------------------------------------------")

        # Remove from task list the tasks that are already finished
        tasks_to_run = eltype(task_list)[]
        for task in task_list
            if task_finished(task)
                print_flush(log, "$(task_title(task)) is finished: won't run.")
            else
                push!(tasks_to_run, task)
            end
        end
        print_flush(log, "Number of tasks to run: $(length(tasks_to_run))")
        print_flush(log, "-------------------------------------------------------------")

        # Create a list that will contain the list of nodes currently in use,
        # to retain them if other nodes are not required anymore
        nodes_currently_in_use = Node[] 
        for (irun, task) in enumerate(tasks_to_run)
            local node
            local inode = nothing
            # Take an available channel task (will be blocked if no task is available)
            used_task = take!(available_tasks)
            # Update list of nodes currently in use
            @lock lock_nodes begin
                inode = findfirst(n -> n.running_tasks < ntasks_per_node, nodelist)
                if isnothing(inode)
                    error("Could not find a node with available tasks.")
                end
                node = nodelist[inode]
                if node.running_tasks == 0
                    push!(nodes_currently_in_use, node)
                end
                node.running_tasks += 1
            end
            print_flush(log, "$irun: running $(task_title(task)) in node $(name(node)) ($(node.running_tasks) in this node)")
            # Launch process that executes the task in the available node
            t = @spawn try
                # Executes the task in the node. If the execution fails (for example, if the command
                # returns a nonzero exit status), report the error, and check if the task finished anyway.
                command_failed = false
                try
                    process = run_task_on_node(cluster_type, task_run, name(node), task)
                    wait_command!(process, task; task_finished, on_close = () -> print_flush(log, 
                        "$irun: $(task_title(task)) in node $(name(node)) is finished, but its command did not exit after $(options.close_delay) s: connection closed."
                    ))
                catch err
                    command_failed = true
                    print_flush(log, "$irun: error running $(task_title(task)) in node $(name(node)): $(sprint(showerror, err))")
                end
                # When the task finishes, report to the log file and return the node to the channel list.
                # A task that is not finished is reported differently depending on its command having
                # failed or not: if the command exited without errors, the task script ran to the end,
                # and what is most likely wrong is `task_finished` itself.
                if task_finished(task)
                    print_flush(log, "$irun: $(task_title(task)) in node $(name(node)) finished successfully after $(canonicalize(now() - init_time)).")
                elseif command_failed
                    print_flush(log, "$irun: $(task_title(task)) in node $(name(node)) finished with errors after $(canonicalize(now() - init_time)).")
                else
                    atomic_add!(ntasks_without_marker, 1)
                    print_flush(log, "$irun: $(task_title(task)) in node $(name(node)): command exited successfully after $(canonicalize(now() - init_time)), but the task is not finished: check task_finished, as the file that marks the task as finished was not produced.")
                end
            finally
                # Always return the node and the available task, otherwise the remaining tasks
                # would wait forever for them
                @lock lock_nodes begin
                    node.running_tasks -= 1
                    if node.running_tasks == 0
                        filter!(!=(node), nodes_currently_in_use)
                    end
                end
                put!(available_tasks, used_task)
            end
            push!(julia_tasks, t)
        end
        # This loop runs until all tasks finish. If there are free nodes, reconfigure
        # the job to release the free nodes and keep only the nodes currently in use.
        # The node running the job script (and this process) is never released, because
        # that would terminate the job, and with it all running tasks.
        release_nodes = !isnothing(ihost)
        while any(!istaskdone, julia_tasks)
            release_nodes && @lock lock_nodes begin
                nodes_to_keep = copy(nodes_currently_in_use)
                host_node in nodes_to_keep || push!(nodes_to_keep, host_node)
                if length(nodes_to_keep) < length(nodelist)
                    nodes_to_release = filter(!in(nodes_to_keep), nodelist)
                    try
                        update_job!(cluster_type, name.(nodes_to_keep), name.(nodes_to_release))
                        empty!(nodelist)
                        append!(nodelist, nodes_to_keep)
                        print_flush(log, "> $(length(nodes_to_release)) nodes released. Keeping nodes: $(join(name.(nodelist), ", "))")
                    catch err
                        # If the cluster refuses to release the nodes, keep them and do not try again
                        release_nodes = false
                        print_flush(log, "> Could not release idle nodes, which will be kept until the end of the job. Error: $(sprint(showerror, err))")
                    end
                end
            end
            sleep(options.sleep)
        end

        # Report final
        print_flush(log, "-------------------------------------------------------------")
        print_flush(log, "finished all tasks:")
        print_flush(log, " - tasks finished successfully: $(sum(task_finished, task_list))")
        print_flush(log, " - tasks finished with errors: $(sum(!task_finished, task_list))")
        if ntasks_without_marker[] > 0
            print_flush(log, " - tasks whose command exited successfully but did not finish: $(ntasks_without_marker[])")
        end
        print_flush(log, "=============================================================")
        print_flush(log, "End Coaraci managed submissions: $(format(now(), "yyyy-mm-dd HH:MM:SS"))")
        print_flush(log, "Total running time: $(canonicalize(now() - init_time))")
        print_flush(log, "=============================================================")
    end
end

end
