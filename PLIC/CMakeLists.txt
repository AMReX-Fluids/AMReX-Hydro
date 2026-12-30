target_include_directories(
   amrex_hydro
   PUBLIC
   $<BUILD_INTERFACE:${CMAKE_CURRENT_LIST_DIR}>
   )

target_sources(
   amrex_hydro
   PRIVATE
   hydro_plic.H
   hydro_plic.cpp
   hydro_plic_K.H
   hydro_plic_curvature_K.H
   hydro_plic_normals_K.H
   hydro_plic_owkes_desjardins.cpp
   hydro_plic_owkes_desjardins_K.H
   hydro_plic_reconstruction.cpp
   hydro_plic_surface_tension.H
   hydro_plic_surface_tension.cpp
   )

# HydroUtils::ComputeFluxesOnBoxFromState accepts advection_type "PLIC" when PLIC is built
target_compile_definitions(amrex_hydro PRIVATE HYDRO_USE_PLIC)
