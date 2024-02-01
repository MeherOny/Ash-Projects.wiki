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
`conda install --name <myenvironment> numpy`
