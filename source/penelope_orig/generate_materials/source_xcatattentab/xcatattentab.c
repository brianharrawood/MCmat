#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include "atten_info.h"
#include "xraylib.h"
/* This program generates attenuation tables for use with the XCAT phantom.
	Materials and compositions are defined in atten_info.h, which came almost
	unmodified from the XCAT 2.0 distribution. I only added some preprocessor
	variables (ATN_NTISSUES and ATN_ATOMS_PER_TISS) that define the size of 
	some of the arrays. 
	
	The output is a table that has a two line header. The first line
	contains the number of energies (number of rows containing data) and
	the number of tissues (defined in atten_info.h). The second line contains
	the material names. The body of the table is one line for
	each energy in the specified range.  On each line there are
	tab separated columns containing the energy followed by the
	attenuation coefficient (in per cm) for each material.

	The attenuation coeficients are computed using total Cross Sections from
	the xraylib package (http://ftp.esrf.eu/pub/scisoft/xraylib/readme.html
	Reference:
		A. Brunetti, M. Sanchez del Rio, B. Golosio,
		A. Simionovici and A. Somogyi, "A library for X-ray
		matter interaction cross sections for X-ray fluorescence
		applications", Spectrochimica Acta B 59 (2004) 1725-1731.

	Written by: Eric Frey, December 9, 2010.
    Modified by: Paul Segars, October 22, 2020.
*/

int ATN_NTISSUES = 0;
struct MediaInfo Tissue[1000];

/*--------------------------------------------------------------*/   
/*--------------------------------------------------------------*/   
void NEXTLINE(FILE *fp)
/*----------------------------------------
** advance file pointer (fp) to next line.
**----------------------------------------
*/
{    
  int c = 0;
  
  while(c != '\n' && c != EOF)
    c = fgetc(fp);
}   /* end NEXTLINE subroutine*/ 

int ParseLINE(char *string, int *mu_id, float *mu_frac, int flag)
{
   char *token; 
   int count = 0;

   token = strtok(string, ",");
   do
   {
      if(flag == 0)
        mu_id[count] = atoi(token);
      else
        mu_frac[count] = atof(token); 
      count++;
   }
   while (token = strtok(NULL, ","));
   return count;
}

void Read_Material_Defs(char *filename)
{
  FILE *fp;
  unsigned long int i, j;
  char name[200], line1[200], line2[200];
  float density;
  unsigned long int num;
  int count1, count2;

  printf("\n\nReading material definition file.");

  /* Open input file */
  if( (fp = fopen(filename, "r")) == NULL )
    {
    printf("\nCannot open material definition file.");
    exit(1);
    }

  NEXTLINE(fp);
  NEXTLINE(fp);
  NEXTLINE(fp);
  NEXTLINE(fp);
  NEXTLINE(fp);
  NEXTLINE(fp);

  i = fscanf(fp, "%s %f %s %s", &name, &density, line1, line2);
  num = 0;
  while(i != EOF)
    {
    num++;
    i = fscanf(fp, "%s %f %s %s", &name, &density, line1, line2);
    }
  fclose(fp);

  ATN_NTISSUES = num;

  printf("\nNumber of tissues = %i", ATN_NTISSUES);

  if( (fp = fopen(filename, "r")) == NULL )
    {
    printf("\nCannot open material definition file.");
    exit(1);
    }

  NEXTLINE(fp);
  NEXTLINE(fp);
  NEXTLINE(fp);
  NEXTLINE(fp);
  NEXTLINE(fp);
  NEXTLINE(fp);

  for(i = 0; i < ATN_NTISSUES; i++)
    {
    fscanf(fp, "%s %f %s %s", &name, &density, line1, line2);
    sprintf(Tissue[i].Name, name);
    Tissue[i].Density = density;

    printf("\nReading Tissue: %s", name);

    count1 = ParseLINE(line1, Tissue[i].AtomNum, Tissue[i].AtomFracW, 0);
    count2 = ParseLINE(line2, Tissue[i].AtomNum, Tissue[i].AtomFracW, 1);

    if(count1 != count2)
      {
      printf("\nError in the material definition for %s; number of materials does not equal the number of fractions!", Tissue[i].Name);
      exit(1);
      }
    Tissue[i].Num_elements = count1;
    }

  fclose(fp);
}

int main(int argc, char **argv)
{
	int iTissue, iEnergy;
	double dStartE, dDeltaE, dMaxE, dEnergy;
	double dDensity,  dSumCS, dMu, dSumMass, dWeightFrac;
	int iNumE, iAtom, iAtomNum;
	FILE *fpOut;

	XRayInit();

	if (argc != 6){
		fprintf(stderr,"xcatattentab startE deltaE maxE material_file outfile\n");
		fprintf(stderr,"Generates attenuation table of attenuation coefficients\n");
		return(1);
	}

	*++argv;
	dStartE=atof(*argv);
	dDeltaE=atof(*++argv);
	dMaxE=atof(*++argv);
	if (dStartE <= 0.0 || dMaxE <= dStartE || dDeltaE <= 0.0){
		fprintf(stderr,"Illegal values of startE, deltaE or maxE");
		fprintf(stderr,"startE=%.2lf, deltaE=%.2lf, maxE=%.2lf\n",
			dStartE, dDeltaE, dMaxE);
	}
	iNumE=ceil((dMaxE-dStartE)/dDeltaE)+1;

    Read_Material_Defs(*++argv);

	fpOut=fopen(*++argv,"w");
	fprintf(stderr,"\n%f\t%d\t%d\n", dDeltaE, iNumE, ATN_NTISSUES);

	/* Print Header */
	fprintf(fpOut,"E");
	for(iTissue=0; iTissue < ATN_NTISSUES; ++iTissue)
		fprintf(fpOut,"\t%s",Tissue[iTissue].Name);
	fprintf(fpOut,"\n");
	for(iEnergy=0; iEnergy < iNumE; ++iEnergy){
		dEnergy=dStartE+dDeltaE*iEnergy;
		fprintf(fpOut,"%.1f\t",dEnergy);
		for(iTissue=0; iTissue < ATN_NTISSUES; ++iTissue){
			dDensity=Tissue[iTissue].Density;
			dSumMass=0.0;
			dSumCS=0.0;
			for(iAtom=0; iAtom < Tissue[iTissue].Num_elements; ++iAtom){  //was ATN_ATOMS_PER_TISS
				iAtomNum=Tissue[iTissue].AtomNum[iAtom];
				dWeightFrac=Tissue[iTissue].AtomFracW[iAtom];
				dSumMass += dWeightFrac;
				if (!(dWeightFrac == 0.0 || iAtomNum == 0) )
					dSumCS += CS_Total(iAtomNum, (float)dEnergy)*dWeightFrac;
			}
			dMu=dDensity*dSumCS/dSumMass;
			fprintf(fpOut,"\t%.8g",dMu);
		}
		fprintf(fpOut,"\n");
	}
}
