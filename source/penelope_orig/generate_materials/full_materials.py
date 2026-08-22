#Welcome to the material file creation wrapper!
#This wrapper takes 2 command line arguments
#1: Path to a spreadsheet of material densities and elemental compositions (see documentation for more detail)
#2: The kVp to be used in the simulation, for linear attenuation binary
#3: The output directory
#This wrapper outputs the following materials:
#1. .mcgpu material files in input/phantom/generated_materials/mcgpu_materials
#2. Linear attenuation binary for rtcat (input/phantom/generated_materials/lin_att_{kV}kV_{number of materials}materials.bin)
#3. Conversion table (input/phantom/generated_materials/conversion_table_{kV}kV_{number of materials}materials.in)
#Example:
# python material_wrapper.py material_composition.xlsx 120 material_files/output/
#Python dependencies: numpy, pandas
# - Nick Felice (10 Sep 2021)

import os
import sys
import numpy as np
import pandas as pd

def get_z(df):
    names = df.keys()
    z = [name for name in names if isinstance(name, int)]
    return z

def make_MC_IDs(df, z):
    comps = []  
    names = []
    MC_ID_map = {} 

    #user's definitions take precedent
    if 'MC ID' in df.keys():
        for i, j in df.iterrows():
            MC_ID_map[j['Name']] = j['MC ID']
    else: 
        #read material composition into array
        mats = 0 
        for i, j in df.iterrows():
            comp = [j[x] for x in z]
            if len(comp)>0:
                comps.append(comp)
                names.append(j['Name']) 
                mats += 1
        comps = np.array(comps)

        #now have 2d array; rows: material, cols: composition
        current_mc_id = 1
        for i in range(len(comps)):
            curr_row = comps[i]
            #get indices of all instances of this row
            instances = np.where(np.all(comps==curr_row, axis=1))
            #if first instance, create new MC ID
            if i==instances[0][0]:
                MC_ID_map[names[i]] = current_mc_id
                current_mc_id += 1
            #otherwise, set MC ID to be the same as the first instance
            else:
                MC_ID_map[names[i]] = MC_ID_map[names[instances[0][0]]]

    return MC_ID_map 

def make_mcgpu_input(df, z, out_dir, mcgpu_dir, mc_ids):
    f_mat = open(out_dir + 'temp_mat_composition_bash.txt', 'w')	#create material composition file
    
    #iterate through rows of spreadsheet, filling in matcomp file
    #keep track of which mc IDs have been used to reduce extraneous .mcgpu files
    used_mc_ids = []
    for i, j in df.iterrows():
        if mc_ids[j['Name']] in used_mc_ids:
            continue
        #get number of elements with non-zero mass fractions
        n_nonzero = 0
        for x in z:
            if j[x]!=0:
                n_nonzero += 1
        #write material name and density, along with commands for mcgpu file maker
        #if j['No. of elements with non-zero mass fractions']==1:
        if n_nonzero==1:
            f_mat.write('1,' + str(j['Name']) + ',' + str(n_nonzero) + ',')
        else:		
            f_mat.write('1,' + str(j['Name']) + ',' + str(n_nonzero) + ',2,')
        #for each z value, check if nonzero composition; if so, write to file
        for val in z:
            if j[val]!=0:
                if n_nonzero==1:
                    f_mat.write(str(val) + ',')
                else:
                    f_mat.write(str(val) + ',' + str(j[val]) + ',')
        #write density and output location, as well as more commands for mcgpu file maker
        f_mat.write('2,' + str(j['Density']) + ',2,' + str(j['Name']) + '.mat,')
        f_mat.write('\n')
        used_mc_ids.append(mc_ids[j['Name']])
    f_mat.close()
	

def make_xcatatten_file(df, z, out_dir):
    #create xcatattentab input file and write header
    f_atten = open(out_dir + 'temp_xcatattentab_params.txt', 'w')
    f_atten.write('Material Definitions\nMaterials defined by:\nName\nDensity\nList of Elements\nFraction of Elements')
    
    #iterate through the rows
    for i, j in df.iterrows():
        #write material name and density
        f_atten.write('\n\n' + str(j['Name']) + '\n' + str(j['Density']) + '\n')
        #write list of elements
        first = True
        for val in z:
            if j[val]!=0:
                if first==False:
                    f_atten.write(',' + str(val))
                else:
                    f_atten.write(str(val))
                    first=False
        f_atten.write('\n')
        #write elemental composition
        first=True
        for val in z:
            if j[val]!=0:
                if first==False:
                    f_atten.write(',' + str(j[val]))
                else:
                    f_atten.write(str(j[val]))
                    first=False
    
    f_atten.close()

def convert_lin_att(temp, org_ids, out_dir):
    #get lin att file from xcatattentab
    f_hu = open(temp, 'r')
    
    #fill 2d list with contents of .txt file
    row = []
    while True:
        line = f_hu.readline()
        #if line is empty, eof
        if not line:
        	break
        #split each column into a different entry and append to list
        row.append(line.split())
    
    f_bin = open(out_dir + 'linear_attenuation.bin', 'wb')
    mat_counter = 0
    #write lin att values to binary file	
    for j in range(len(row[0])):
        #ignore first column (energies)
        if j==0:
            continue
        #if fewer materials have been written than the current organ id
        #then we need to fill in missing material by adding kV*4 bytes to the file
        while mat_counter<org_ids[j-1]:
            #catch up by filling in dummy values
            for i in range(len(row)):
                #ignore first row (labels)
                if i==0:
                    continue
                str_val = np.array([row[i][1]])
                f_val = str_val.astype(np.float32)
                bits = bytearray(f_val)
                f_bin.write(bits)
            mat_counter+=1
        #once material and organ id match, fill in lin att values for the organ
        for i in range(len(row)):
            if i==0:
                continue
            str_val = np.array([row[i][j]])
            f_val = str_val.astype(np.float32)
            bits = bytearray(f_val)
            f_bin.write(bits)
        mat_counter+=1
    f_bin.close()
    return 

def make_conv_table(df, out_dir, mc_ids):
    #create conversion table .txt file
    f_con = open(out_dir + 'conversion_table.in', 'w')
    
    #write header	
    f_con.write('# ORGAN_ID\tORGAN_NAME\tMC_MATERIAL\tDENSITY [g/cm3]\n')
    #write first block
    for i, j in df.iterrows():
        f_con.write(str(j['Organ ID']) + '\t\t' + str(j['Name']) + '\t' + str(mc_ids[j['Name']]) + '\t\t' + str(j['Density']) + '\n')
    
    #write second block (MC_ID    Name)
    f_con.write('\n#[Monte Carlo material IDs, 2009-09-24]\n')
    used_mc_ids = []
    for i, j in df.iterrows():
        if mc_ids[j['Name']] not in used_mc_ids:
            f_con.write(str(mc_ids[j['Name']]) + '\t' + str(j['Name']) + '\n')
            used_mc_ids.append(mc_ids[j['Name']])
    f_con.close()

def get_organ_ids(df):
    org_ids = []
    for i, j in df.iterrows():
        org_ids.append(j['Organ ID'])
    return org_ids
		
def check_composition_sum(df, z):
    #check that every row adds up to 1
    for i, j in df.iterrows():
        comp = [float(j[x]) for x in z]
        total = sum(comp)
        if total<0.999 or total>1.001:
            print('Warning! Composition of material \"' + j['Name'] + '\" does not add up to 1!')
    return

def generate_materials(mat, kV, out_dir, run_RTcat, run_MCGPU):
    if not os.path.exists(out_dir):
        os.makedirs(out_dir)
    if out_dir[-1]!='/':
        out_dir = out_dir + '/'
    kV = str(kV)
   
    #read spreadsheet into dataframe object
    df = pd.read_excel(mat, engine='openpyxl') 
    #get list of elements used in spreadsheet
    z = get_z(df)
    #get organ IDs
    org_ids = get_organ_ids(df)
    #get monte carlo IDs
    mc_ids = make_MC_IDs(df, z)
   
    if run_MCGPU: 
        #create parameter file for mcgpu
        make_mcgpu_input(df, z, out_dir, 'mcgpu_materials/', mc_ids)
        #make mcgpu material files
        os.system('bash ./scripts/generate_materials/generate_materials.sh ' + out_dir + 'temp_mat_composition_bash.txt ' + out_dir + 'mcgpu_materials ' + kV[:-1])
        #make conversion table	
        make_conv_table(df, out_dir, mc_ids)
   
    if run_RTcat: 
        #create parameter file for xcatattentab
        make_xcatatten_file(df, z, out_dir)
        #make rtcat attenuation file
        lin_att_temp = out_dir + 'temp_rtcat_atten.txt'
        os.system('./scripts/generate_materials/xcatattentab.x 1 1 ' + kV + ' ' + out_dir + 'temp_xcatattentab_params.txt ' + lin_att_temp)
        convert_lin_att(lin_att_temp, org_ids, out_dir)
    
    #make sure that material compositions add up to 1 
    check_composition_sum(df, z)
    
    #delete temp files
    os.system('rm ' + out_dir + 'temp_*')

    return
