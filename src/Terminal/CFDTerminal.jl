# Ultra-Minimal CFDTerminal Module
module CFDTerminal

export start

function start()
    println("CFD.jl Terminal - Type 'exit' to quit")
    
    while true
        print("CFD> ")
        input = readline()
        
        if strip(input) == "exit"
            println("Goodbye!")
            break
        elseif strip(input) == "help"
            println("Commands: help, exit")
        else
            println("Unknown command. Type 'help' for available commands.")
        end
    end
end

end # module CFDTerminal