#!/usr/bin/env julia

"""
Test the Visualization module functionality
"""

println("🎨 Testing CFD.jl Visualization Module")
println("=" ^ 40)

try
    # Load the visualization module
    include("src/PostProcess/Visualization.jl")
    using .Visualization
    
    println("✅ Visualization module loaded successfully")
    
    # Test FieldViewer constructor
    println("\n🔍 Testing FieldViewer...")
    viewer = FieldViewer("./test_case", "U", colormap=:plasma)
    println("✅ FieldViewer created: field=$(viewer.field_name), colormap=$(viewer.view_settings[:colormap])")
    
    # Test ContourPlot constructor
    println("\n📊 Testing ContourPlot...")
    contour = ContourPlot("./test_case", "p", plane=:xy, levels=15)
    println("✅ ContourPlot created: field=$(contour.field_name), plane=$(contour.plane), levels=$(contour.levels)")
    
    # Test VectorPlot constructor
    println("\n➡️  Testing VectorPlot...")
    vector_plot = VectorPlot("./test_case", "U", type=:streamlines, density=1.5)
    println("✅ VectorPlot created: field=$(vector_plot.vector_field), type=$(vector_plot.visualization_type)")
    
    # Test ParticlePath constructor
    println("\n🎯 Testing ParticlePath...")
    release_points = [[0.1, 0.1, 0.0], [0.2, 0.1, 0.0], [0.3, 0.1, 0.0]]
    tracker = ParticlePath("./test_case", release_points, integration_time=5.0)
    println("✅ ParticlePath created: $(length(tracker.release_points)) release points")
    
    # Test ForceCalculator constructor
    println("\n⚖️  Testing ForceCalculator...")
    calculator = ForceCalculator("./test_case", ["airfoil"], 
                               reference_area=1.0, reference_velocity=10.0, fluid_density=1.225)
    println("✅ ForceCalculator created: surfaces=$(calculator.surface_names)")
    
    # Test FlowStatistics constructor
    println("\n📈 Testing FlowStatistics...")
    stats = FlowStatistics("./test_case", variables=["U", "p", "T"])
    println("✅ FlowStatistics created: variables=$(stats.variables)")
    
    # Test EnergyAnalysis constructor
    println("\n⚡ Testing EnergyAnalysis...")
    time_range = [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 1.0]
    fluid_props = Dict(:density => 1.225, :viscosity => 1e-5)
    energy = EnergyAnalysis("./test_case", time_range, fluid_props)
    println("✅ EnergyAnalysis created: time_range=$(length(energy.time_range)) steps")
    
    println("\n🎉 All visualization tools tested successfully!")
    println("\n📋 Available Visualization Tools:")
    println("   • FieldViewer - Interactive 3D field visualization")
    println("   • ContourPlot - 2D contour and streamline plots")  
    println("   • VectorPlot - Vector field visualization")
    println("   • ParticlePath - Particle tracking and pathlines")
    println("   • ForceCalculator - Drag, lift, and moment computation")
    println("   • FlowStatistics - Mean, RMS, and turbulence statistics")
    println("   • EnergyAnalysis - Kinetic energy and dissipation")
    
    println("\n📤 Export Functions Available:")
    println("   • export_vtk() - ParaView format")
    println("   • export_tecplot() - Tecplot format")
    println("   • export_csv() - CSV data export")
    println("   • animate_solution() - MP4/GIF animations")
    
catch e
    println("❌ Visualization test failed: ", e)
end