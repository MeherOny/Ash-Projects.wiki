``Welcome to the Ash-Projects wiki!

#Job launch in ISAAC

````
#!/bin/bash
#SBATCH --job-name=name
#SBATCH --nodes=1
#SBATCH --ntasks=20
#SBATCH --mem=20G
#SBATCH -A ACF-UTK0032
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --time=1:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=`mony@vols.utk.edu
````
# Download data from novogene to ISAAC server
wget -r -c ftp://X202SC24015056-Z01-F001:g7b1d6kc@usftp21.novogene.com:21/


# Conda
In the terminal, I used miniconda installation directly from the website. To check the version use - 
`conda info`\
Also check the cheatsheet: [Conda cheatsheet](https://docs.conda.io/projects/conda/en/4.6.0/_downloads/52a95608c49671267e40c689e0bc00ca/conda-cheatsheet.pdf)\
Packages can be found in conda-forge or bioconda. Google it. bcftools is found through bioconda. 
`conda install bioconda::bcftools`
## via environment activation
`conda activate <myenvironment>`
`conda install numpy`

## via command line option
`conda install --n ash_R numpy
## Play with vcf data 
`conda install bcftools`\
`conda install vcftools`\
`gzip -d USFS_Ash_WGS_GATKfilters_FS-ids_biallelic_maf05_mm90_PASSonly_FA-only.vcf.gz` (to unzip .gz file, don't do unless it's necessary) 

#To calculate nucleotide diversity
`vcftools --vcf all_samples.vcf --window-pi  10000 --out all_samples` 
# to calculate tajima's D
`vcftools --vcf USFS_Ash_WGS_GATKfilters_FS-ids_biallelic_maf05_mm90_PASSonly_FA-only.vcf --TajimaD 10000 --out Famericana_tajima`

# prepare file for PCA
`plink --vcf USFS_Ash_WGS_GATKfilters_FS-ids_biallelic_maf05_mm90_PASSonly_FA-only.vcf --make-bed --chr-set 23`



##. To run vcfR package for popgen analyses we need to load "ape", "poppr", "RColorBrewer", "igraph" in the R environment. Along with vcf .gz file, we need a popdata text file that will have population/indiv information. 
# To download from the remote server, go to the local folder in your computer,\
`scp mony@login.isaac.utk.edu:/path_to_the_file . `

`scp mony@login.isaac.utk.edu:/lustre/isaac/proj/UTK0032/mony/usftp21.novogene.com/01.RawData/T100_A/1_fastqc/T100_A_2_fastqc.html .`

`scp mony@login.isaac.utk.edu:/lustre/isaac/proj/UTK0032/mony/usftp21.novogene.com/T100_A/1_fastqc/T100_A_2_fastqc.html .`
