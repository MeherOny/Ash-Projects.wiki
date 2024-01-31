``Welcome to the Ash-Projects wiki!

#Job launch in ISAAC

````
`#!/bin/bash`
`#SBATCH --job-name=name`
`#SBATCH --nodes=1`
`#SBATCH --ntasks=20`
`#SBATCH --mem=20G`
`#SBATCH -A ACF-UTK0032`
`#SBATCH --partition=short`
`#SBATCH --qos=short`
`#SBATCH --time=1:00:00`
`#SBATCH --mail-type=BEGIN,END,FAIL`
`#SBATCH --mail-user=`mony@vols.utk.edu``
````


