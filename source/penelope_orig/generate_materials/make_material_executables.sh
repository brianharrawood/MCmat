#!/usr/bin/bash

# Shell script to compile executables necessary to create material files
# And place them in the proper directory
# Compiles MC-GPU_create_material_data.f and material.f

echo "Compiling MC-GPU_create_material_data..."
gfortran -O source_MC-GPU_create_material_data/MC-GPU_create_material_data.f source_material/penelope.f -o MC-GPU_create_material_data.x

echo "Compiling material..."
#cd source_material
gfortran source_material/material.f -o penelope_material/material
#mv material ../penelope_material/
#cd .. 

echo "Done!"
