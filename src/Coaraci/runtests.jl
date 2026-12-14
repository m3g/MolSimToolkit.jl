@testsnippet CoaraciTests begin
    using MolSimToolkit: Coaraci
    # Print to stdout
    Coaraci.options.stdout = true
    Coaraci.options.sleep = 0.05
    @kwdef struct TestTask 
        title::String
        delay::Float64
        output_file::String
    end
    task_finished(t::TestTask) = begin
        if t.title == "ERR"
            return false
        end
        isfile(t.output_file)
    end
    task_title(t::TestTask) = t.title
    function task_run(t::TestTask) 
        sleep(t.delay)
        open(t.output_file, "w") do io
            println(io, "Task $(t.title) finished.")
        end
        return nothing
    end
end

@testitem "Argument errors" setup=[CoaraciTests] begin
    if haskey(ENV, "CLUSTER_INTERFACE_TEST")
        pop!(ENV, "CLUSTER_INTERFACE_TEST")
    end
    task_list = [ TestTask("A", 0.1, tempname()), TestTask("B", 0.2, tempname()) ]
    @test_throws ArgumentError Coaraci.simulate(task_list; task_finished, task_title, task_run)
    ENV["CLUSTER_INTERFACE_TEST"] = "true"
    @test_throws ArgumentError Coaraci.simulate(task_list; task_finished, task_title)
    @test_throws ArgumentError Coaraci.simulate(task_list; task_run, task_title)
    @test_throws ArgumentError Coaraci.simulate(task_list; task_run, task_finished)
end

@testitem "Cluster interface test" setup=[CoaraciTests] begin
    ENV["CLUSTER_INTERFACE_TEST"] = "true"
    task_list = [ TestTask("A", 0.1, tempname()), TestTask("B", 0.2, tempname()) ]
    rm.(getfield.(task_list,:output_file); force=true)
    Coaraci.simulate(task_list; task_run, task_finished, task_title)
    @test all(task_finished, task_list)
    @test occursin("finished all tasks:", read("coaraci.log", String))
    @test occursin("finished with errors: 0", read("coaraci.log", String))

    # One task fails:
    rm.(getfield.(task_list,:output_file); force=true)
    push!(task_list, TestTask("ERR", 0.3, tempname()))
    Coaraci.simulate(task_list; task_run, task_finished, task_title)
    @test sum(task_finished, task_list) == 2
    @test occursin("finished with errors: 1", read("coaraci.log", String))
    # The command of ERR exited without errors: the task is not finished because
    # `task_finished` does not recognize it as such
    @test occursin("ERR in node node3: command exited successfully", read("coaraci.log", String))
    @test occursin("but did not finish: 1", read("coaraci.log", String))

    # Two tasks per node
    task_list = [ TestTask("A", 0.1, tempname()), TestTask("B", 0.2, tempname()) ]
    rm.(getfield.(task_list,:output_file); force=true)
    Coaraci.simulate(task_list; task_run, task_finished, task_title, ntasks_per_node=2)
    @test sum(task_finished, task_list) == 2
    @test occursin("2 in this node", read("coaraci.log", String))
    @test occursin("Keeping nodes: node1", read("coaraci.log", String))

    # Three tasks per node, 4 tasks
    task_list = [ TestTask("$c", 0.2, tempname()) for c in 'A':'D' ] 
    rm.(getfield.(task_list,:output_file); force=true)
    Coaraci.simulate(task_list; task_run, task_finished, task_title, ntasks_per_node=3)
    @test sum(task_finished, task_list) == 4
    @test occursin("3 in this node", read("coaraci.log", String))
    @test occursin("D in node node2 finished", read("coaraci.log", String))
    # Test don´t run tasks finished
    Coaraci.simulate(task_list; task_run, task_finished, task_title, ntasks_per_node=3)
    @test occursin("A is finished: won't run", read("coaraci.log", String))

    # More tasks than nodes
    task_list = [ TestTask( "$c", 0.1 * rand(1:3), tempname()) for c in 'A':'Z' ]
    rm.(getfield.(task_list,:output_file); force=true)
    Coaraci.simulate(task_list; task_run, task_finished, task_title, ntasks_per_node=1)
    @test occursin("finished successfully: 26", read("coaraci.log", String))
    rm.(getfield.(task_list,:output_file); force=true)
    Coaraci.simulate(task_list; task_run, task_finished, task_title, ntasks_per_node=3)
    @test occursin("running O in node node5 (3 in this node)", read("coaraci.log", String))
    @test occursin("finished successfully: 26", read("coaraci.log", String))
    rm.(getfield.(filter(t -> t.title[1] > 'H', task_list),:output_file); force=true)
    Coaraci.simulate(task_list; task_run, task_finished, task_title, ntasks_per_node=3)
    @test occursin("Number of tasks to run: 18", read("coaraci.log", String))
    @test occursin("finished successfully: 26", read("coaraci.log", String))

    # Test overloading the internal functions
    Coaraci.task_finished(t::TestTask) = isfile(t.output_file)
    Coaraci.task_title(t::TestTask) = t.title
    function Coaraci.task_run(t::TestTask) 
        sleep(t.delay)
        open(t.output_file, "w") do io
            println(io, "Task $(t.title) finished.")
        end
        return nothing
    end
    task_list = [ TestTask("$c", 0.2, tempname()) for c in 'A':'D' ] 
    rm.(getfield.(task_list,:output_file); force=true)
    Coaraci.simulate(task_list; ntasks_per_node=3)
    @test sum(task_finished, task_list) == 4

end

@testitem "Batch host is never released" setup=[CoaraciTests] begin
    ENV["CLUSTER_INTERFACE_TEST"] = "true"
    # The task in the batch host (node1) finishes first, while the others are still running
    task_list = [ TestTask("A", 0.2, tempname()), TestTask("B", 0.8, tempname()), TestTask("C", 0.8, tempname()) ]
    rm.(getfield.(task_list,:output_file); force=true)
    Coaraci.simulate(task_list; task_run, task_finished, task_title)
    log = read("coaraci.log", String)
    @test sum(task_finished, task_list) == 3
    @test occursin("Batch host (never released): node1", log)
    @test occursin("Keeping nodes: node1, node2, node3", log)
    @test !occursin("Batch host released", log)
    @test !occursin("Could not release", log)

    # Batch host that is not the first node: it is kept, even if idle
    ENV["CLUSTER_INTERFACE_TEST_BATCH_HOST"] = "node5"
    rm.(getfield.(task_list,:output_file); force=true)
    Coaraci.simulate(task_list[1:2]; task_run, task_finished, task_title)
    log = read("coaraci.log", String)
    @test occursin("Keeping nodes: node1, node2, node5", log)
    @test !occursin("Batch host released", log)

    # Batch host not in the list of nodes: nodes are not released
    ENV["CLUSTER_INTERFACE_TEST_BATCH_HOST"] = "other"
    rm.(getfield.(task_list,:output_file); force=true)
    Coaraci.simulate(task_list; task_run, task_finished, task_title)
    log = read("coaraci.log", String)
    @test sum(task_finished, task_list) == 3
    @test occursin("idle nodes won't be released", log)
    @test !occursin("nodes released", log)
    pop!(ENV, "CLUSTER_INTERFACE_TEST_BATCH_HOST")

    # The cluster refuses to release the nodes: the tasks run until the end
    ENV["CLUSTER_INTERFACE_TEST_FAIL_UPDATE"] = "true"
    rm.(getfield.(task_list,:output_file); force=true)
    Coaraci.simulate(task_list; task_run, task_finished, task_title)
    log = read("coaraci.log", String)
    @test sum(task_finished, task_list) == 3
    @test count("Could not release idle nodes", log) == 1
    @test occursin("Cluster refused to release nodes", log)
    @test !occursin("nodes released", log)
    pop!(ENV, "CLUSTER_INTERFACE_TEST_FAIL_UPDATE")
end

@testitem "Failed task commands do not block the remaining tasks" setup=[CoaraciTests] begin
    ENV["CLUSTER_INTERFACE_TEST"] = "true"
    # The tasks finish (write their output), but the command fails afterwards, as when
    # the simulation script returns a nonzero exit status. With 5 nodes, the first 5 tasks
    # fail, and the remaining 2 can only run if their nodes are returned.
    function failing_task_run(t::TestTask)
        task_run(t)
        t.title in ("F", "G") || run(`false`)
        return nothing
    end
    task_list = [ TestTask("$c", 0.1, tempname()) for c in 'A':'G' ]
    rm.(getfield.(task_list,:output_file); force=true)
    t = @async Coaraci.simulate(task_list; task_run=failing_task_run, task_finished, task_title)
    @test timedwait(() -> istaskdone(t), 30.0) == :ok
    log = read("coaraci.log", String)
    @test count("error running", log) == 5
    @test occursin("running F in node", log)
    @test occursin("running G in node", log)
    @test occursin("finished successfully: 7", log)
end

@testitem "Finished tasks whose command does not exit" setup=[CoaraciTests] begin
    ENV["CLUSTER_INTERFACE_TEST"] = "true"
    close_delay = Coaraci.options.close_delay
    Coaraci.options.close_delay = 0.3
    # The tasks finish (write their output), but their command does not exit, as when a process
    # left running in the node keeps the ssh connection open. With 5 nodes, the remaining 2 tasks 
    # can only run if the commands of the first 5 are closed.
    function hanging_task_run(t::TestTask)
        task_run(t)
        t.title in ("F", "G") || sleep(100)
        return nothing
    end
    task_list = [ TestTask("$c", 0.1, tempname()) for c in 'A':'G' ]
    rm.(getfield.(task_list,:output_file); force=true)
    t = @async Coaraci.simulate(task_list; task_run=hanging_task_run, task_finished, task_title)
    @test timedwait(() -> istaskdone(t), 30.0) == :ok
    log = read("coaraci.log", String)
    @test count("connection closed", log) == 5
    @test occursin("running F in node", log)
    @test occursin("finished successfully: 7", log)
    @test !occursin("error running", log)

    # The command exits within the delay after the task is finished: it is not closed
    Coaraci.options.close_delay = 5.0
    slow_exit_task_run(t::TestTask) = (task_run(t); sleep(0.5); nothing)
    rm.(getfield.(task_list,:output_file); force=true)
    Coaraci.simulate(task_list; task_run=slow_exit_task_run, task_finished, task_title)
    log = read("coaraci.log", String)
    @test !occursin("connection closed", log)
    @test occursin("finished successfully: 7", log)
    Coaraci.options.close_delay = close_delay
end

@testitem "Tasks whose command succeeds without finishing" setup=[CoaraciTests] begin
    ENV["CLUSTER_INTERFACE_TEST"] = "true"
    # The commands run and exit without errors, but `task_finished` looks for a file that the
    # task script never creates, exactly as when `finish_file` does not match what the simulation
    # script produces. These must be distinguished in the log from the tasks whose command failed.
    marker_not_produced(t::TestTask) = isfile(t.output_file * ".finished")
    task_list = [ TestTask("$c", 0.1, tempname()) for c in 'A':'C' ]
    rm.(getfield.(task_list,:output_file); force=true)
    Coaraci.simulate(task_list; task_run, task_finished=marker_not_produced, task_title)
    log = read("coaraci.log", String)
    @test count(": command exited successfully", log) == 3
    @test count("check task_finished", log) == 3
    @test !occursin("error running", log)
    @test !occursin("finished with errors after", log)
    @test occursin("but did not finish: 3", log)
    @test occursin("finished with errors: 3", log)
    # The commands did run: their output files were written
    @test all(isfile, getfield.(task_list,:output_file))

    # A task whose command fails is reported as an error, and not as a missing marker
    failing_task_run(t::TestTask) = (task_run(t); run(`false`); nothing)
    rm.(getfield.(task_list,:output_file); force=true)
    Coaraci.simulate(task_list; task_run=failing_task_run, task_finished=marker_not_produced, task_title)
    log = read("coaraci.log", String)
    @test count("error running", log) == 3
    @test count("finished with errors after", log) == 3
    @test !occursin(": command exited successfully", log)
    @test !occursin("but did not finish:", log)

    # Tasks that do finish are not affected
    rm.(getfield.(task_list,:output_file); force=true)
    Coaraci.simulate(task_list; task_run, task_finished, task_title)
    log = read("coaraci.log", String)
    @test occursin("finished successfully: 3", log)
    @test !occursin(": command exited successfully", log)
    @test !occursin("but did not finish:", log)
end

@testitem "Coaraci commands as processes" setup=[CoaraciTests] begin
    if !Sys.iswindows()
        close_delay = Coaraci.options.close_delay
        Coaraci.options.close_delay = 0.2
        # Process that does not exit after the task is finished: it is closed
        p = run(`sleep 30`; wait=false)
        closed = Ref(false)
        @test Coaraci.wait_command!(p, nothing; task_finished = _ -> true, on_close = () -> closed[] = true)
        @test closed[]
        @test timedwait(() -> !process_running(p), 5.0) == :ok
        # Process that exits normally, before the task is finished
        p = run(`true`; wait=false)
        @test !Coaraci.wait_command!(p, nothing; task_finished = _ -> false, on_close = () -> nothing)
        # Process that fails
        p = run(`false`; wait=false)
        @test_throws ErrorException Coaraci.wait_command!(p, nothing; task_finished = _ -> false, on_close = () -> nothing)
        Coaraci.options.close_delay = close_delay
    end
end
