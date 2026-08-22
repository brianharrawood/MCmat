#----------------------------------------------------------------------------
# Setup the project

cmake_minimum_required(VERSION 3.16)

project(MCmat LANGUAGES Fortran)

set(FVERSION "-std=f95")
set(CMAKE_Fortran_FLAGS "-cpp -ffixed-line-length-132")

# Fortran
add_executable(MCmat src/MCmat.f)

install(TARGETS MCmat  DESTINATION ${PROJECT_SOURCE_DIR}/../bin)

enable_testing()

add_test(NAME Unit_00_rn WORKING_DIRECTORY ../test COMMAND "./MCmat" "air," "6," "0.000134," "7," "0.755268," "8," "0.231781," "17," "0.012817,"   "0.001205," "./")
add_test(NAME Unit_00_d1 WORKING_DIRECTORY ../test COMMAND "diff" "air.mat" "air.mat.gold")
## needs 'float compare' not diff!
##add_test(NAME Unit_00_d2 WORKING_DIRECTORY ../test COMMAND "diff" "air.mcmat" "air.mcmat.gold")

