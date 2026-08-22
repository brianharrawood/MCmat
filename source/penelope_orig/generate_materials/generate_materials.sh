#!/usr/bin/bash
filename="$1"
outdir="$2"
n_energies="$3"

mkdir -p $outdir

#check if filename is an absolute path; if not, make it one
if [ "${filename:0:1}" != "/" ]; then
    filename="${PWD}/${filename}"
fi 

#go to directory with material executable
#material executable will not run outside of its own directory
cd scripts/generate_materials/penelope_material

#create PENELOPE 2006 material file for each material
IFS=''
while read LINE; do
	echo "${LINE//,/$'\n'}" | ./material
done < $filename

#return to generate_materials directory
cd ../

#create .mcgpu files from PENELOPE material files
for matfilename in penelope_material/*.mat;
do
	matfilename=$(echo $matfilename | sed 's|.*/||')
	input="500,${n_energies}5000\n25000\npenelope_material/$matfilename\n${matfilename%.*}.mcgpu"
	echo -e $input | ./MC-GPU_create_material_data.x
done

#return to base directory
cd ../..

rm scripts/generate_materials/penelope_material/*.mat
mv scripts/generate_materials/*.mcgpu $outdir
