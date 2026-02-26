Okay, I am trying to make sense of the data. Melissa has sent me one excel file which has all samples. I think we have a subset of the samples as they mentioned previously that 'greenhouse' samples have been discarded. I still dont know the total number of samples which is a bummer but we will get to that. Aaron has a tar gz file of all the raw data. I am running a command which tells me the total number of files in it without extracting the tar file.
```bash
tar --list --file=seed_field_study_raw_data.tar.gz | wc -l
```
The above command took a lot of time so I have killed it. Instead we can just extract all the files and then count the number of total files.
```bash
tar -xvzf seed_field_study_raw_data.tar.gz
```
while the data is being extract, I wanted to see how can I check the integrity of the files after they have been extracted. Long answer short, you really cannot. Just wish that you get no error message.

Okay, so we have got the extracted files. I am unclear on the number of samples in this study. However, the number of fastq files are 178 so therefore, for now, I will assume number of samples are 89. I am going to move this data over to my folder. 
```bash
cd /home/cloud/beant_projects/beant-propagule-pressure-metagenome/raw_data
mv ../../../raw_data/seed/onufrak/seed_field_study/raw_data/* .
```
So, I could not move all the files in this dir cause it looks like we dont have enough space here. That means we have to stay in the original folder. I am moving all the data back and will continue the analyses there.

Base directory - `/mnt/vast/projects/SEED/analyses`

### 1. Know as much as you can about data

Let's count the number of sequences in each file in our raw data.

Base directory - `/mnt/vast/projects/SEED/analyses/1_QC`

Commands used - 
```bash
#!/bin/bash

# Output file
output="sequence_counts.tsv"
echo -e "Sample\tNum_Sequences" > "$output"

for file in *.fastq.gz; do
    # Extract sample name (remove .fast.gz extension)
    sample=$(basename "$file" .fastq.gz)
    # Count sequences: total lines divided by 4
    num_seq=$(zcat "$file" | wc -l | awk '{print int($1/4)}')
    echo -e "${sample}\t${num_seq}" >> "$output"
done
```

we can also run fastqc and multiqc on this data using the following command -

```bash
# run fastqc and multiqc

# create conda env fastqc v0.12.1
conda create -n fastqc
conda activate fastqc
conda install bioconda::fastqc

# bash script
#!/bin/bash

# Set the output directory for FastQC results
OUTDIR="fastqc_results"
mkdir -p "$OUTDIR"

# Run FastQC on all .fastq.gz files in the current directory using 8 threads
fastqc -t 8 *.fastq.gz -o "$OUTDIR"

# multiqc
conda create -n multiqc
conda activate multiqc
conda install bioconda::multiqc

# run
cd fastqc_results
multiqc .
mv multiqc_report.html seed_field_study_raw_data_multiqc.html
```

***
Here is the [multiqc report](https://code.ornl.gov/cregger_schadt_labs/metagenome_pipeline/-/blob/main/seed_field_study_raw_data_multiqc.html)
***

### 2. Data pre-processing
Metagenomic data involves a lot of pre-processing steps. The first is adapter removal and quality trimming.

#### 1. Adapter removal

Base directory - `/mnt/vast/projects/SEED/analyses/2_data_preprocessing/1_adapter_removal`

Commands used -
```bash
#!/bin/bash
# using Aaron's script (changed some parameters according to DOE JGI metagenome workflow)

for forward_file in *.R1.fastq.gz
do
name=`basename $forward_file | sed 's/.R1.fastq.gz//'`
reverse_file=`echo $forward_file | sed 's/R1/R2/'`
echo Performing quality control on `basename $forward_file` and `basename $reverse_file`

/home/cloud/raw_data/software/bbmap/bbduk.sh \
	in1=$forward_file \
	in2=$reverse_file \
	ref=/home/cloud/raw_data/software/bbmap/resources/adapters.fa \
	qtrim=r \
	trimq=10 \
	ktrim=r \
	k=23 \
	mink=11 \
	minlen=51 \
	maxns=4 \
	minavgquality=2 \
	trimpolya=5 \
	trimpolygright=5 \
	hdist=1 \
	tpe \
	tbo \
	threads=10 \
	stats=/mnt/vast/projects/SEED/analyses/2_data_preprocessing/1_adapter_removal/$name.trimmed.stats.txt 
	out1=/mnt/vast/projects/SEED/analyses/2_data_preprocessing/1_adapter_removal/adapter_free_reads/$name.trimmed.r1.fastq.gz \
	out2=/mnt/vast/projects/SEED/analyses/2_data_preprocessing/1_adapter_removal/adapter_free_reads/$name.trimmed.r2.fastq.gz
done
```

Please refer to this page for each parameter meaning - https://manpages.ubuntu.com/manpages/jammy/man1/bbduk.sh.1.html

This step is completed and not a lot of reads are removed which is good news. I have checked multiqc report and adapters seem to not be in there anymore.

#### 2. phiX removal

Base directory - `/mnt/vast/projects/SEED/analyses/2_data_preprocessing/2_phiX_removal`

Commands used -
```bash
for forward in /mnt/vast/projects/SEED/analyses/2_data_preprocessing/2_phiX_removal/*R1.fastq.gz
do
name=`basename $forward | sed 's/_trimmed_R1.fastq.gz//'`
reverse=`echo $forward | sed 's/R1/R2/'`

echo Filtering out phi-x contamination from `basename $forward` and `basename $reverse`

bbduk.sh \
	-Xmx60g \
	in=$forward \
	in2=$reverse \
	threads=10 \
	ref=/home/cloud/raw_data/software/bbmap/resources/phix174_ill.ref.fa.gz \
	k=31 \
	hdist=1 \
	out=/mnt/vast/projects/SEED/analyses/2_data_preprocessing/2_phiX_removal/clean_reads/"$name"_phiX_removed_R1.fastq.gz \
	out2=/mnt/vast/projects/SEED/analyses/2_data_preprocessing/2_phiX_removal/clean_reads/"$name"_phiX_removed_R2.fastq.gz \
	stats=/mnt/vast/projects/SEED/analyses/2_data_preprocessing/2_phiX_removal/clean_reads/"$name"_phiX_removed_stats.txt
done
```

This was super fast and I have checked a couple of summary files and it looks like very small amount of reads are removed (8-10) reads so great news.

#### 3. Contaminant DNA removal

Next step is contaminant DNA removal. Believe it or not, in this step, the metagenome data is mapped to human, mouse, dog, and other common microbes genome and mapped reads are removed. This is interesting, I am thinking if we these can contaminate the sample then what else we should be thinking about.

Base directory - `/mnt/vast/projects/SEED/analyses/2_data_preprocessing/3_contaminant_removal`

Commands used -
```bash
for forward in /mnt/vast/projects/SEED/analyses/2_data_preprocessing/3_contaminant_removal/*R1.fastq.gz 
do

	name=`basename $forward | sed 's/_phiX_removed_R1.fastq.gz//'`
	reverse=`echo $forward | sed 's/R1/R2/'`

	echo Running bbsplit on $name

	bbsplit.sh \
		-Xmx100g \
		ref=/home/cloud/raw_data/software/bbmap/resources/RQCFilterData/commonMicrobes/fusedERPBBmasked2.fa.gz,/home/cloud/raw_data/software/bbmap/resources/RQCFilterData/human_genome/hg19_masked.fa.gz,/home/cloud/raw_data/software/bbmap/resources/RQCFilterData/cat_genome/cat_masked.fa.gz,/home/cloud/raw_data/software/bbmap/resources/RQCFilterData/dog_genome/dog_masked.fa.gz,/home/cloud/raw_data/software/bbmap/resources/RQCFilterData/mouse_genome/mouse_masked.fa.gz \
		in=$forward \
		in2=$reverse \
		minid=93 \
		threads=10 \
		pairedonly=true \
		outu=/mnt/vast/projects/SEED/analyses/2_data_preprocessing/3_contaminant_removal/clean_reads/"$name"_decontam_R1.fastq.gz \
		outu2=/mnt/vast/projects/SEED/analyses/2_data_preprocessing/3_contaminant_removal/clean_reads/"$name"_decontam_R2.fastq/gz \
&> /mnt/vast/projects/SEED/analyses/2_data_preprocessing/3_contaminant_removal/clean_reads/"$name"_decontam_summary.txt

done
```

#### 4. Error correction
This is the step where I am losing a lot of reads and it's pissing me off. So finally we decided that we will go with mincount = 2 and hcf - 0.6. We are losing a lot of reads here however there is no point using lenient error correction here cause kraken2 and probably every other classifier won't classify any sequences in which minimizer of the k-mer only appears once. I can only hope from here on that I am able to have medium quality contigs. I don't know for now, just fingers crossed. It really sucks that we don't have enough sequence data.

Base directory - `/mnt/vast/projects/SEED/analyses/2_data_preprocessing/4_error_correction`

Commands used -
```bash
for forward in /mnt/vast/projects/SEED/analyses/2_data_preprocessing/4_error_correction//*R1.fastq.gz
do
	name=`basename $forward | sed 's/_decontam_R1.fastq.gz//'`
	reverse=`echo $forward | sed 's/R1/R2/'`

	echo Running bbcms on $name

	bbcms.sh \
	-Xmx100g \
	threads=10 \
	in=$forward \
	in2=$reverse \
out=/mnt/vast/projects/SEED/analyses/2_data_preprocessing/4_error_correction/clean_reads/"$name"_correct_R1.fastq.gz \
out2=/mnt/vast/projects/SEED/analyses/2_data_preprocessing/4_error_correction/clean_reads/"$name"_correct_R2.fastq.gz \
	mincount=2 \
	hcf=0.6 \
	ecc=t \
	overwrite=t \
	&> /mnt/vast/projects/SEED/analyses/2_data_preprocessing/4_error_correction/clean_reads/"$name"_correct_summary.txt
done
```
In this step, we are losing 40-80% of the sequences. But this is what Melissa and I have decided to move on with for now.

> **IMPORTANT** - Contigs were so bad quality with error corrected data that at the end we decided NOT TO apply this step. So for next steps (taxonomy assignment and assembly), I used the decontaminated reads. You might have to see what suits best for your data.

***

### 3. Taxonomic classification using Kraken2

Okay, so the first step is to build a database. We need bacterial, archaeal, and fungal genomes. The first time I did it, I downloaded the genomes using `k2 download-library` with default parameters. As it turns out, it downloads the genomes just from NCBI RefSeq which is the manual curation of the database. However, we need both RefSeq and GenBank. But wait there is a catch. It turns out that even THAT is not enough. There is another database maintained by people in Australia that has the MOST comprehensive list of bacterial and archeael genomes and I have read enough papers for now to realize that database is the most important thing for classification of metagenome samples. Idea being more comprehensive the database is, better is the classification, which makes sense. So, now I am trying to build a kraken database which has GTDB (bac and arc) and fungal genomes from NCBI RefSeq and GenBank. I am still not sure if this will work but I think this is the way to go.

UPDATE - the above method does not work, of course. I have put in multiple github issues to see if I can combine GTDB and NCBI fungal genomes to make one kraken db but I don't think that's possible. So, instead, what we can do is first classify the sequences only using NCBI fungal DB and then classify the remaining ones (unclassified) using GTDB. I think this might work.

FINALLY, I WAS ABLE TO MAKE THIS WORK! HERE IS THE PROCESS -

I built GTDB database and NCBI fungal genomes database separately. The index file size for GTDB turned out to be 645G and so 504G mem on our VM was not enough. I submitted ticket to increase the RAM and they actually did it. We got 944G of RAM and I was able to run kraken2 with GTDB and guess what we got 50% classification for just bacterial and archeael. For fungi, we got 4%. This is combined - 54%. I'd take it. 

> **NOTE** - you don't have to run the database build steps. They have already been built.

Base directory - `/home/cloud/raw_data/software/kraken2.1.6`

Commands used to build database -
```bash
# download from source code
wget https://github.com/DerrickWood/kraken2/archive/refs/tags/v2.1.6.zip
unzip v2.1.6.zip

# cd and install
cd kraken2.1.6/
./install_kraken2.sh .

# download GTDB database (07-01-2025 15:09) 
wget https://genome-idx.s3.amazonaws.com/kraken/k2_gtdb_genome_reps_20250609.tar.gz
tar -xzvf k2_gtdb_genome_reps_20250609.tar.gz

# IMPORTANT - this GTDB is already built for k2 to use

# download fungal genomes from both Refseq and Genbank
./k2 download-library --db fungal_genomes --library fungi --assembly-source all --threads 10

# build the k2 fungal database
./k2 build --db fungal_genomes/ --kmer 39 --masker-threads 10 --threads 15
```

Commands used for GTDB classification -
```bash
for forward in ./*R1.fastq.gz

do
	base=$(basename $forward | sed 's/_decontam_R1.fastq.gz//')
	reverse=$(echo $forward | sed 's/R1/R2/')

	echo $base
	/home/cloud/raw_data/software/kraken2.1.6/k2 classify \
		--use-names \
		--use-daemon \
		--db /home/cloud/raw_data/software/kraken2.1.6/GTDB \
		--threads 10 \
		--confidence 0.21 \
		--paired \
		--minimum-hit-groups 2 \
		--report ./output/"$base"_kraken2_report.txt \
		--output ./output/"$base"_kraken2_output.txt \
		--log ./output/"$base"_kraken2_logfile.txt \
		$forward $reverse
done
```

Commands used for NCBI fungi classification -
```bash
for forward in ./*R1.fastq.gz

do
	base=$(basename $forward | sed 's/_decontam_R1.fastq.gz//')
	reverse=$(echo $forward | sed 's/R1/R2/')

	echo $base
	/home/cloud/raw_data/software/kraken2.1.6/k2 classify \
		--use-names \
		--use-daemon \
		--db /home/cloud/raw_data/software/kraken2.1.6/fungi_manual_DB \
		--threads 10 \
		--confidence 0.21 \
		--paired \
		--minimum-hit-groups 2 \
		--report ./output/"$base"_kraken2_report.txt \
		--output ./output/"$base"_kraken2_output.txt \
		--log ./output/"$base"_kraken2_logfile.txt \
		$forward $reverse
done
```

### 4. Bracken - GTDB

To calculate relative abundances and usual microbial ecology stats, we need to run bracken on kraken reports.

Base directory - `/mnt/vast/projects/SEED/analyses/11_braken_prok`

Commands used -
```bash
# conda env - NOTE - Use pixi env
conda activate bracken

# run bracken
for i in input_reports/*txt
do
	sample=$(basename $i "_kraken2_report.txt")
	echo $sample

	est_abundance.py -i $i -k /home/cloud/raw_data/software/kraken2.1.6/GTDB/database*kmer_distrib -o output_reports/${sample}_bracken_prok.txt -t 5
done

# combine reports
combine_bracken_outputs.py --files *txt --names 16842_0_f_1_1,16842_0_f_1_2,16842_0_f_1_3,16842_0_f_1_4,16842_0_f_2_1,16842_0_f_2_2,16842_0_f_2_3,16842_0_f_2_4,16842_100_f_1_1,16842_100_f_1_2,16842_100_f_1_3,16842_100_f_1_4,16842_100_f_2_1,16842_100_f_2_3,16842_100_f_2_4,16842_200_f_1_1,16842_200_f_1_2,16842_200_f_1_3,16842_200_f_1_4,16842_200_f_2_1,16842_200_f_2_3,16842_200_f_2_4,16842_50_f_1_1,16842_50_f_1_2,16842_50_f_1_3,16842_50_f_1_4,16842_50_f_2_1,16842_50_f_2_2,16842_50_f_2_4,6909_0_f_1_1,6909_0_f_1_2,6909_0_f_1_3,6909_0_f_1_5,6909_0_f_2_1,6909_0_f_2_2,6909_0_f_2_3,6909_0_f_2_5,6909_100_f_1_1,6909_100_f_1_2,6909_100_f_1_3,6909_100_f_1_4,6909_100_f_2_1,6909_100_f_2_2,6909_100_f_2_4,6909_100_f_2_5,6909_200_f_1_2,6909_200_f_1_3,6909_200_f_1_4,6909_200_f_2_2,6909_200_f_2_3,6909_200_f_2_4,6909_200_f_2_5,6909_50_f_1_2,6909_50_f_1_3,6909_50_f_1_4,6909_50_f_2_1,6909_50_f_2_2,6909_50_f_2_3,6909_50_f_2_4,8360D_0_f_1_1,8360D_0_f_1_2,8360D_0_f_1_3,8360D_0_f_1_4,8360D_0_f_2_1,8360D_0_f_2_2,8360D_0_f_2_3,8360D_0_f_2_4,8360D_100_f_1_1,8360D_100_f_1_2,8360D_100_f_1_3,8360D_100_f_1_4,8360D_100_f_2_1,8360D_100_f_2_2,8360D_100_f_2_5,8360D_200_f_1_1,8360D_200_f_1_2,8360D_200_f_1_3,8360D_200_f_1_4,8360D_200_f_2_2,8360D_200_f_2_3_TIME02_88,8360D_200_f_2_5,8360D_50_f_1_1,8360D_50_f_1_2,8360D_50_f_1_3,8360D_50_f_1_4,8360D_50_f_2_1,8360D_50_f_2_3,8360D_50_f_2_4,8360D_50_f_2_5 -o seed_field_bracken_prok_combined_report.txt

# alpha div
conda install conda-forge::numpy
conda install conda-forge::scipy

# Output file for results
output_file="alpha_diversity_results.txt"
echo -e "Sample\tSh\tBP\tSi\tISi\tF" > "$output_file"   # Header

for report in output_reports/*_bracken_prok.txt
do
    SAMPLE=$(basename "$report" "_bracken_prok.txt")
    
    echo "Processing $SAMPLE"	
    Sh=$(alpha_diversity.py -f "$report" -a Sh | awk '{print $NF}')
    BP=$(alpha_diversity.py -f "$report" -a BP | awk '{print $NF}')
    Si=$(alpha_diversity.py -f "$report" -a Si | awk '{print $NF}')
    ISi=$(alpha_diversity.py -f "$report" -a ISi | awk '{print $NF}')
    F=$(alpha_diversity.py -f "$report" -a F | awk -F': ' '/^Fisher.s index:/ {print $2}')

    echo -e "${SAMPLE}\t${Sh}\t${BP}\t${Si}\t${ISi}\t${F}" >> "$output_file"
done
```

### 5. Bracken - Fungal NCBI

Base directory - `/mnt/vast/projects/SEED/analyses/10_braken_fungi`

Commands used -
```bash
# install braken - use Pixi
conda create -n braken
conda activate braken
conda install bioconda::bracken

# I think GTDB is already built for bracken, not sure

# build fungal
bracken-build -d fungi_manual_DB/ -t 40 -k 39 -l 150

# gives an error of course! - Argument list too long
# sifting through github issues tell me that removing genome fasta files from library folder can do the trick

# we have back up here - fungi_NCBI
rm *fna

# issue solved, fasta files were library/added/, they should be in library/. DB is complete.

# run bracken
conda activate bracken

# run command
for i in input_reports/*txt
do
	sample=$(basename $i "_kraken2_report.txt")
	echo $sample

	est_abundance.py -i $i -k /home/cloud/raw_data/software/kraken2.1.6/fungi_manual_DB/database150mers.kmer_distrib -o output_reports/${sample}_bracken_euk.txt -t 5
done

# combine reports
combine_bracken_outputs.py --files *txt --names 16842_0_f_1_1,16842_0_f_1_2,16842_0_f_1_3,16842_0_f_1_4,16842_0_f_2_1,16842_0_f_2_2,16842_0_f_2_3,16842_0_f_2_4,16842_100_f_1_1,16842_100_f_1_2,16842_100_f_1_3,16842_100_f_1_4,16842_100_f_2_1,16842_100_f_2_3,16842_100_f_2_4,16842_200_f_1_1,16842_200_f_1_2,16842_200_f_1_3,16842_200_f_1_4,16842_200_f_2_1,16842_200_f_2_3,16842_200_f_2_4,16842_50_f_1_1,16842_50_f_1_2,16842_50_f_1_3,16842_50_f_1_4,16842_50_f_2_1,16842_50_f_2_2,16842_50_f_2_4,6909_0_f_1_1,6909_0_f_1_2,6909_0_f_1_3,6909_0_f_1_5,6909_0_f_2_1,6909_0_f_2_2,6909_0_f_2_3,6909_0_f_2_5,6909_100_f_1_1,6909_100_f_1_2,6909_100_f_1_3,6909_100_f_1_4,6909_100_f_2_1,6909_100_f_2_2,6909_100_f_2_4,6909_100_f_2_5,6909_200_f_1_2,6909_200_f_1_3,6909_200_f_1_4,6909_200_f_2_2,6909_200_f_2_3,6909_200_f_2_4,6909_200_f_2_5,6909_50_f_1_2,6909_50_f_1_3,6909_50_f_1_4,6909_50_f_2_1,6909_50_f_2_2,6909_50_f_2_3,6909_50_f_2_4,8360D_0_f_1_1,8360D_0_f_1_2,8360D_0_f_1_3,8360D_0_f_1_4,8360D_0_f_2_1,8360D_0_f_2_2,8360D_0_f_2_3,8360D_0_f_2_4,8360D_100_f_1_1,8360D_100_f_1_2,8360D_100_f_1_3,8360D_100_f_1_4,8360D_100_f_2_1,8360D_100_f_2_2,8360D_100_f_2_5,8360D_200_f_1_1,8360D_200_f_1_2,8360D_200_f_1_3,8360D_200_f_1_4,8360D_200_f_2_2,8360D_200_f_2_3_TIME02_88,8360D_200_f_2_5,8360D_50_f_1_1,8360D_50_f_1_2,8360D_50_f_1_3,8360D_50_f_1_4,8360D_50_f_2_1,8360D_50_f_2_3,8360D_50_f_2_4,8360D_50_f_2_5 -o seed_field_bracken_fungi_combined_report.txt

# calculate alpha diversity with the previous script
```

### 6. Contigs using SPAdes

> This analyses was run on work Mac cause it was painfully slow on VM

Base directory - `/mnt/vast/projects/SEED/analyses/6_metaspades`

Commands used -
```bash
# soft link decontam reads
ln -s ../../2_data_preprocessing/3_contaminant_removal/clean_reads/*fastq.gz .

# run script
nohup ./metaspades_script.sh &

# script ran, now let's remove contigs smaller than 500 bp
conda create -n seqkit #v2.10
conda activate seqkit
conda install -c bioconda seqkit

# run script
bash filter_contigs.sh
```

metaspades_script.sh -

```bash
#!/bin/bash

# Specify k-mer lengths (comma-separated, no spaces)
KMER_LIST="33,55,77,99,127"

# deltoides samples
for R1 in input_reads/8*R1*gz; do
    SAMPLE=$(basename "$R1" _decontam_R1.fastq.gz)
    R2="input_reads/${SAMPLE}_decontam_R2.fastq.gz"
    OUTDIR="./output/$SAMPLE"

    echo "Processing sample: $SAMPLE"

    # If contigs.fasta already exists, skip this sample
    if [ -f "$OUTDIR/contigs.fasta" ]; then
        echo "contigs.fasta found for $SAMPLE, skipping..."
        continue
    fi

    # Run MetaSPAdes
    metaspades.py --meta --only-assembler -t 10 -m 100 -k "$KMER_LIST" -1 "$R1" -2 "$R2" -o "$OUTDIR"

    # Remove tmp directory after processing
    if [ -d "$OUTDIR/tmp" ]; then
        echo "Cleaning up tmp directory for $SAMPLE"
        rm -rf "$OUTDIR/tmp"
    fi
done
```

filter_contigs.sh -

```bash
for dir in ./output/*/
do
	if [ -f "$dir/contigs.fasta" ]; then
		seqkit seq -m 500 "$dir/contigs.fasta" -o "$dir/filtered_contigs.fasta"
	fi
done
```

Then, to count the number of contigs -

```bash
#!/bin/bash

# Output file
output="contig_count.tsv"
echo -e "Sample\tNum_Contigs\tNum_Filtered_Contigs" > "$output"

for dir in ./output/*
do
    if [ -d "$dir" ]; then
        if [ -f "$dir/contigs.fasta" ] && [ -f "$dir/filtered_contigs.fasta" ]; then
            num_contigs=$(grep -c "^>" "$dir/contigs.fasta")
            num_filt_contigs=$(grep -c "^>" "$dir/filtered_contigs.fasta")
            sample=$(basename "$dir")
            echo -e "${sample}\t${num_contigs}\t${num_filt_contigs}" >> "$output"
        fi
    fi
done
```

### 7. Map reads to contigs to get coverage and other stats

Base directory - `/mnt/vast/projects/SEED/analyses/6_metaspades/7_map_reads_to_contigs`

Commands used -
```bash
# reads dir and put clean reads there
mkdir reads && cd reads
ln -s ../../2_data_preprocessing/3_contaminant_removal/clean_reads/*gz .

# run script
#!/bin/bash

for contig in ../../final_files/contigs/*fasta
do
    sample=$(basename "$contig" "_filtered_contigs.fasta")
    forward="reads/${sample}_decontam_R1.fastq.gz"
    reverse="reads/${sample}_decontam_R2.fastq.gz"

    echo "Processing Sample: $sample"
    echo "Contig file: $contig"
    echo "Forward reads file: $forward"
    echo "Reverse reads file: $reverse"

    # Existence checks
    if [[ ! -f "$contig" ]]; then
        echo "ERROR: Contig file $contig not found! Skipping $sample"
        continue
    fi
    if [[ ! -f "$forward" ]]; then
        echo "ERROR: Forward reads file $forward not found! Skipping $sample"
        continue
    fi
    if [[ ! -f "$reverse" ]]; then
        echo "ERROR: Reverse reads file $reverse not found! Skipping $sample"
        continue
    fi

    # Create necessary directories
    mkdir -p "./output/$sample"
    mkdir -p "index/$sample"

    # Set proper output file paths
    output_sam="./output/$sample/mapped.sam"

    # Index with BBMap
    echo "Indexing $contig for $sample"
    bbmap.sh ref="$contig" path="index/$sample" > "./output/$sample/index.log" 2>&1

    # Map reads with BBMap, logging output for debugging
    echo "Mapping reads for $sample"
    bbmap.sh \
        covstats="./output/$sample/covstats.txt" \
        covhist="./output/$sample/covhist.txt" \
        basecov="./output/$sample/basecov.txt" \
        bincov="./output/$sample/bincov.txt" \
        bhist="./output/$sample/bhist.txt" \
        qhist="./output/$sample/qhist.txt" \
        aqhist="./output/$sample/aqhist.txt" \
        lhist="./output/$sample/lhist.txt" \
        ihist="./output/$sample/ihist.txt" \
        gchist="./output/$sample/gchist.txt" \
        path="index/$sample" \
        in="$forward" \
        in2="$reverse" \
        out="$output_sam" \
        minid=0.90 \
        maxindel=3000 \
        statsfile="./output/$sample/mapping_stats.txt" \
        threads=20 > "./output/$sample/bbmap.log" 2>&1

    # Check if mapping output was successful
    if [[ ! -s "$output_sam" ]]; then
        echo "ERROR: Output SAM file $output_sam was not created or is empty for $sample"
    else
        echo "Successfully created $output_sam for $sample"
    fi

    echo "Done with $sample"
    echo "----------------------------"

done
```

### 8. Prokaryotic gene prediction using Prodigal - structural annotation

Base directory - `/mnt/vast/projects/SEED/analyses/8_prodigal`

Commands used -
```bash
# input
mkdir input_contigs && cd input_contigs
ln -s ../../final_files/contigs/*fasta .

# output
mkdir output

# run
#!/bin/bash

# variables
INPUT_PATH=input_contigs/*fasta
OUTPUT_PATH=output/

# loop
for i in $INPUT_PATH
do
	SAMPLE=$(basename $i _contigs.fasta)
	echo $SAMPLE

	mkdir -p $OUTPUT_PATH/$SAMPLE

	# prodigal is in PATH
	prodigal \
		-a $OUTPUT_PATH/$SAMPLE/${SAMPLE}_prodigal_proteins.faa \
		-c \
		-d $OUTPUT_PATH/$SAMPLE/${SAMPLE}_prodigal_genes.fna \
		-o $OUTPUT_PATH/$SAMPLE/${SAMPLE}_prodigal.gff3 \
		-f gff \
		-i $i \
		-m \
		-p meta
done
```

NOTE - Since, this is bacterial and archaeal gene annotation, the gff3 file produced by Prodigal only contains CDS features. Also, the shortest length of the gene created by Prodigal is 90 bp. Next is eukaryotic gene annotation using Metaeuk.

### 9. Eukaryotic gene prediction using Metaeuk - structural annotation

Base directory - `/mnt/vast/projects/SEED/analyses/9_metaeuk`

Commands used -
```bash
# go to metaeuk in pixi_pacjages and run
pixi shell

# come back to the analyses dir
mkdir input output

# download UniProt DB
mkdir database
metaeuk databases UniRef90 database/UniRef90 tmp --force-reuse

# tmp dir
export TMPDIR=/home/cloud/raw_data/seed/onufrak/seed_field_study/analyses/9_metaeuk/tmp

# then run again database command AND it worked!

# activate metaeuk through pixi
cd /home/cloud/raw_data/pixi_packages/metaeuk
pixi shell

# come back to analysis dir
nohup ./metaeuk_script.sh > metaeuk.log 2>&1 &

# let's keep genes with min lenth 75 (aa 25)
# go to seqkit dir pixi and run
pixi shell

# come back, make directory for filtered annotation
mkdir -p output/filtered_annotation

# gene filter
./filter_genes.sh

# protein filter
./filter_proteins.sh

# extract gene ids from filtered file to filter gff
./extract_ids.sh

# filter gff
./filter_gff.sh

# gene seq, protein seq, and gff file are all filtered (min len 75) and are present in output/filtered_annotation
```

Please see below scripts used in this annotation step -
`metaeuk_script.sh` -

```bash
#!/bin/bash

DB="database/UniRef90"  # Edit to path of your MetaEuk database
INPUT_DIR="input"

for FILE in "${INPUT_DIR}"/*_filtered_contigs.fasta; do
    SAMPLE=$(basename "$FILE" _filtered_contigs.fasta)
    OUTPUT_DIR="output/${SAMPLE}_tempFolder"

    if [ -d "$OUTPUT_DIR" ]; then
	echo "Skipping $SAMPLE: output folder exists."
	continue
    fi
    
    echo "Processing $SAMPLE..."

    metaeuk easy-predict "$FILE" "$DB" "output/${SAMPLE}_metaeuk" "output/${SAMPLE}_tempFolder" \
	--min-length 40 \
	-e 1e-4 \
	--metaeuk-eval 0.001 \
	--metaeuk-tcov 0.6 \
	--max-exon-sets 1
done
```

`filter_genes.sh` -

```bash
#!/bin/bash

for i in output/*codon*
do
	sample=$(basename $i "_metaeuk.codon.fas")
	seqkit seq -m 75 $i > output/filtered_annotation/${sample}_metaeuk.condon.filtered.fas
done
```

`filter_proteins.sh` -

```bash
#!/bin/bash

for i in output/*_metaeuk.fas
do
	sample=$(basename $i "_metaeuk.fas")
	seqkit seq -m 25 $i > output/filtered_annotation/${sample}_metaeuk.filtered.fas
done
```

`extract_ids.sh` -

```bash
#!/bin/bash

for i in output/filtered_annotation/*codon*
do
	sample=$(basename $i "_metaeuk.codon.filtered.fas")
	grep "^>" $i | sed 's/^>//' | cut -d'|' -f1 > output/filtered_annotation/valid_ids/${sample}_valid_ids.txt
done
```

`filter_gff.sh` -

```bash
#!/bin/bash

for i in output/*gff
do
	sample=$(basename $i "_metaeuk.gff")
	ids=output/filtered_annotation/valid_ids/${sample}_valid_ids.txt

	awk 'NR==FNR{ids[$1]; next} {
  match($9, /Target_ID=([^;]+)/, arr);
  if(arr[1] in ids) print
}' $ids $i > output/filtered_annotation/${sample}_metaeuk.filtered.gff
done 
```

### 10. Merge prok and euk gene annotation

Now that we have structurally annotated prokaryotic and eukaryotic genes, we need to merge them together. gene files need to merged. protein files need to be merged. and accordingly gff files need to be merged. Please note this step is a little confusing. It took me a lot of time to figure out how to merge them. These scripts worked for me however they may have to be tweaked in order to fit your needs.

Base directory - `/mnt/vast/projects/SEED/analyses/12_final_annotation`

Commands used -
```bash
# make input dirs for prok and euk annotation
mkdir euk prok

# cd into each and soft link input files
cd prok
ln -s ../../8_prodigal/output/*/*prodigal* .

cd euk
ln -s ../../9_metaeuk/output/filtered_annotation/*fas .
ln -s ../../9_metaeuk/output/filtered_annotation/*gff .

# after days of coding, I finally was able to make this work

# python script to merge gff3 - merge_gff.py

# use this script in bash for loop
./merge_gff_script.sh

# the above sript merges metaeuk and prodigal gff3, next script is used to extract prodigal sequences using final gff3 IDs
./extract_prodigal_sequences_script.sh
./extract_prodigal_sequences_proteins_script.sh

# combine metaeuk and extracted prodigal sequences 
pixi shell # in seqkit dir
./concatenate_genes.sh
./concatenate_proteins.sh

# add header lines to gff files
./add_header_line_gff3.sh
```

So, here is the idea behind this script. Genes usually should not overlap (esp in prok, they can in euk genomes). If a prodigal gene and metaeuk gene overlaps by at least 1 bp, this script keeps the metaeuk gene and throws out the prodigal one. Therefore, before and after merging, number of metaeuk genes remain the same but it decreases for prodigal ones.

`merge_gff.py` -

```python
#!/usr/bin/env python3

import sys
from collections import defaultdict

def parse_gff_line(line):
    """Parse GFF line and return relevant fields"""
    if line.startswith('#') or not line.strip():
        return None

    fields = line.strip().split('	')
    if len(fields) < 9:
        return None

    return {
        'seqid': fields[0],
        'source': fields[1], 
        'type': fields[2],
        'start': int(fields[3]),
        'end': int(fields[4]),
        'score': fields[5],
        'strand': fields[6],
        'phase': fields[7],
        'attributes': fields[8],
        'line': line.strip()
    }

def calculate_overlap(start1, end1, start2, end2):
    """Calculate overlap length between two intervals"""
    return max(0, min(end1, end2) - max(start1, start2) + 1)

def main():
    if len(sys.argv) != 4:
        print("Usage: python merge_gff.py metaeuk.gff prodigal.gff output.gff")
        sys.exit(1)

    metaeuk_file, prodigal_file, output_file = sys.argv[1:4]

    # Read MetaEUK CDS features
    metaeuk_cds = defaultdict(list)  # seqid -> list of CDS intervals
    metaeuk_lines = []

    with open(metaeuk_file, 'r') as f:
        for line in f:
            parsed = parse_gff_line(line)
            if parsed:
                metaeuk_lines.append(line.strip())
                if parsed['type'] == 'CDS':
                    metaeuk_cds[parsed['seqid']].append((parsed['start'], parsed['end']))
            else:
                metaeuk_lines.append(line.strip())

    # Read Prodigal CDS and filter overlaps
    prodigal_lines = []

    with open(prodigal_file, 'r') as f:
        for line in f:
            parsed = parse_gff_line(line)
            if parsed:
                if parsed['type'] == 'CDS':
                    # Check overlap with MetaEUK CDS on same sequence
                    keep_cds = True
                    if parsed['seqid'] in metaeuk_cds:
                        for met_start, met_end in metaeuk_cds[parsed['seqid']]:
                            overlap = calculate_overlap(parsed['start'], parsed['end'], met_start, met_end)
                            if overlap >= 90:
                                keep_cds = False
                                break

                    if keep_cds:
                        prodigal_lines.append(line.strip())
                else:
                    prodigal_lines.append(line.strip())
            else:
                prodigal_lines.append(line.strip())

    # Write merged output
    with open(output_file, 'w') as f:
        # Write MetaEUK lines first
        for line in metaeuk_lines:
            f.write(line + '\n')

        # Write filtered Prodigal lines
        for line in prodigal_lines:
            f.write(line + '\n')

    print(f"Merged GFF written to {output_file}")

if __name__ == "__main__":
    main()
```

`merge_gff_script.sh` -

```bash
#!/bin/bash

for meta in euk/*_metaeuk.filtered.gff
do
	SAMPLE=$(basename $meta "_metaeuk.filtered.gff")
	
	mkdir -p output/${SAMPLE}

	PROK=prok/${SAMPLE}_prodigal.gff3
	OUTPUT=output/${SAMPLE}/${SAMPLE}_combined.gff3

	./merge_gff.py $meta $PROK $OUTPUT
done
```

`extract_prodigal_sequences_script.sh` -

```bash
#!/bin/bash

mkdir -p output_prodigal/genes

for prod in prok/*_prodigal_genes.fna
do
	SAMPLE=$(basename $prod "_prodigal_genes.fna")
	GFF=output/${SAMPLE}/${SAMPLE}_combined.gff3
	FASTA=prok/${SAMPLE}_prodigal_genes.fna
	OUTPUT=output_prodigal/genes/${SAMPLE}_prodigal_genes_extracted.fna

	./extract_prodigal_sequences.py $GFF $FASTA $OUTPUT
done
```

`extract_prodigal_sequences.py` -

```python
#!/usr/bin/env python3

import sys
import re
from Bio import SeqIO

def extract_prodigal_ids(gff_file):
    """Extract ID values from Prodigal features in GFF file"""
    prodigal_ids = set()

    with open(gff_file, 'r') as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue

            fields = line.strip().split('\t')
            if len(fields) >= 9:
                source = fields[1]
                attributes = fields[8]

                # Check if source contains "Prodigal"
                if "Prodigal" in source:
                    # Extract ID from attributes (first key-value pair)
                    id_match = re.search(r'ID=([^;]+)', attributes)
                    if id_match:
                        prodigal_ids.add(id_match.group(1))

    return prodigal_ids

def extract_id_from_fasta_header(header):
    """Extract ID from Prodigal FASTA header format"""
    # Example: >NODE_1_length_120334_cov_2.529811_1 # 249 # 2060 # 1 # ID=1_1;partial=00;start_type=ATG;...
    # Look for ID= in the header
    id_match = re.search(r'ID=([^;]+)', header)
    if id_match:
        return id_match.group(1)
    return None

def filter_fasta_sequences(fasta_file, target_ids, output_file):
    """Extract sequences from FASTA file that match target IDs using BioPython"""
    sequences_written = 0

    with open(output_file, 'w') as f_out:
        for record in SeqIO.parse(fasta_file, "fasta"):
            # Extract ID from the FASTA header
            fasta_id = extract_id_from_fasta_header(record.description)

            if fasta_id and fasta_id in target_ids:
                SeqIO.write(record, f_out, "fasta")
                sequences_written += 1

    return sequences_written

def main():
    if len(sys.argv) != 4:
        print("Usage: python extract_prodigal_sequences_biopython.py annotation.gff sequences.fasta output.fasta")
        sys.exit(1)

    gff_file, fasta_file, output_file = sys.argv[1:4]

    # Extract Prodigal IDs from GFF file
    print("Extracting Prodigal IDs from GFF file...")
    prodigal_ids = extract_prodigal_ids(gff_file)
    print(f"Found {len(prodigal_ids)} Prodigal IDs")

    # Debug: Print first few IDs
    if prodigal_ids:
        print("Sample Prodigal IDs from GFF:")
        for i, pid in enumerate(sorted(prodigal_ids)):
            if i < 5:  # Show first 5
                print(f"  {pid}")
            else:
                break

    # Filter FASTA sequences using BioPython
    print("Filtering FASTA sequences using BioPython...")
    sequences_written = filter_fasta_sequences(fasta_file, prodigal_ids, output_file)

    print(f"Extracted {sequences_written} sequences to {output_file}")

if __name__ == "__main__":
    main()
```

`extract_prodigal_sequences_protein_script.sh` -

```bash
#!/bin/bash

mkdir -p output_prodigal/proteins

for prod in prok/*_prodigal_proteins.faa
do
	SAMPLE=$(basename $prod "_prodigal_proteins.faa")
	GFF=output/${SAMPLE}/${SAMPLE}_combined.gff3
	FASTA=prok/${SAMPLE}_prodigal_proteins.faa
	OUTPUT=output_prodigal/proteins/${SAMPLE}_prodigal_proteins_extracted.faa

	./extract_prodigal_sequences.py $GFF $FASTA $OUTPUT
done
```

`concatenate_genes.sh` -

```bash
#!/bin/bash

for meta in euk/*_metaeuk.codon.filtered.fas
do
	SAMPLE=$(basename $meta "_metaeuk.codon.filtered.fas")
	PROD=output_prodigal/genes/${SAMPLE}_prodigal_genes_extracted.fna

	cat $meta $PROD > output/${SAMPLE}/${SAMPLE}_genes_combined.fasta

	seqkit sort -n -i output/${SAMPLE}/${SAMPLE}_genes_combined.fasta > output/${SAMPLE}/${SAMPLE}_genes_combined_sorted.fasta

	rm output/${SAMPLE}/*_genes_combined.fasta
done
```

`concatenate_proteins.sh` -

```bash
#!/bin/bash

for meta in euk/*_metaeuk.filtered.fas
do
	SAMPLE=$(basename $meta "_metaeuk.filtered.fas")
	PROD=output_prodigal/proteins/${SAMPLE}_prodigal_proteins_extracted.faa

	cat $meta $PROD > output/${SAMPLE}/${SAMPLE}_proteins_combined.faa

	seqkit sort -n -i output/${SAMPLE}/${SAMPLE}_proteins_combined.faa > output/${SAMPLE}/${SAMPLE}_proteins_combined_sorted.faa

	rm output/${SAMPLE}/*_proteins_combined.faa
done
```

`add_header_line_gff3.sh` -

```bash
#!/bin/bash

for file in output/*/*gff3
do
	sed -i '1i##gff-version 3' "$file"
done
```

Please let me know if any step is not clear. There are a lot of moving parts to merging annotation, and I'd be happy to help with your data.


## 11. Deduplicate genes and proteins using CD-HIT

Since, we are dealing multiple bacterial and fungal genes and proteins, there are high chances that we have same gene and protein annotated multiple times in the same sample. CD-HIT takes care of that and outputs one representative gene and protein for each cluster.

Base directory - `/mnt/vast/projects/SEED/analyses/13_cdhit`

Commands used -
```bash
# make input output dirs
mkdir input output

# deduplicate genes
./deduplicate_genes.sh

# deduplicate proteins
./deduplicate_proteins.sh
```

`deduplicate_genes.sh` -

```bash
#!/bin/bash

for file in input/genes/*_genes_combined_sorted.fasta
do
    sample=$(basename "$file" "_genes_combined_sorted.fasta")
    echo "processing $sample"

    /mnt/vast/software/cd-hit-v4.8.1-2019-0228/cd-hit-est \
        -M 16000 \
	-T 20 \
	-i "$file" \
        -o output/genes/${sample}_genes_nr.fasta \
        -c 0.9 \
        -n 8 \
	-aS 0.9 \
	-aL 0.9
done
```

`deduplicate_proteins.sh` -

```bash
#!/bin/bash

for file in input/proteins/*faa
do
    sample=$(basename "$file" "_proteins_combined_sorted.faa")
    echo "processing $sample"

    /mnt/vast/software/cd-hit-v4.8.1-2019-0228/cd-hit \
        -i "$file" \
        -o output/proteins/${sample}_proteins_nr.fasta \
        -c 0.9 \
        -n 5 \
	-aS 0.9 \
	-aL 0.9
done
```

## 12. Functional annotation using Eggnog

Now, we have our protein sequences ready to be functionally annotated. This is the step where we apply potential function to these sequences such as Description, KEGG, GO, CAZy etc.

Base directory - `/mnt/vast/projects/SEED/analyses/14_eggnog`

Commands used -
```bash
# earlier I was trying to run eggnog on each file however it turns out that it is going to be computationally very effing slow, the woralkthe workaround is to combine all samples and run on one file. but there is a caveat, how are we going to separate out samples after annotaannotation then. well there is a solution

# add sample names to fasta header
for file in *.fasta; do     sample=$(basename "$file" _proteins_nr.fasta);     sed "s/^>/>${sample}_/" "$file" > "${sample}_renamed.faa"; done

# combine
cat *renamed.faa > seed_metagenome_proteins.faa

# tried this but it is also very computationally intensive - workaround - divide this big file in big chunks of 1M sequences
seqkit split2 -s 1000000 -O output_chunks/ seed_metagenome_proteins_nr.faa

# we have 25 different chunks for the seed_metagenome_proteins.faa file now
# run emapper (homology searches) on chunks (for loop)
./emapper_loop.sh

# eggnog fucinggg ran on chunks, hell yeah, now combine the seed ortholog for annotation step
cat *seed_orthologs > input_file.emapper.seed_orthologs

# FINALLY, run the annotation step
./eggnog_script.sh

# great it finally ran! now all the annotations for all the samples are in just one file, however before combining our protein sequences we made sure that sample ID is in the header line so that we can separate it out later. Well now is the time

# make a new dir in output dir
cd output_annotation && mkdir individual_files

# run this script
./split_annotation.sh

# now every annotation is in their respective sample file. however, we have a problem - ID in annotation file do not match ID in tpm counts file - I have made a script to rename ID in annotation file
./rename_IDs_script.sh

# great now the IDs match, there is some extra info for the genes starting with UniRef - I don't need that
for f in *.tsv; do   awk -F'\t' '{
    split($1,a,"|");
    $1 = a[1];
  }1' OFS='\t' "$f" > "${f}.tmp" && mv "${f}.tmp" "$f"; done

# great now we have clean annotation files and tpm files ready for differentail test!
```

`emapper_loop.sh` -
```bash
#!/bin/bash

MAX_JOBS=5

for f in input/output_chunks/*faa; do
	chunk=$(basename "$f" ".faa")
	emapper.py -m diamond \
		--dmnd_db /mnt/vast/databases/eggnog/eggnog_proteins.dmnd \
		--no_annot \
		--no_file_comments \
		--cpu 16 \
		-i "$f" \
		-o output_chunks/"$chunk" &

	# Wait for a job to finish when we hit the limit
	if (( $(jobs -r -p | wc -l) >= MAX_JOBS )); then
		wait -n
	fi
done

# Wait for remaining jobs to complete
wait
```

`eggnog_script.sh` -

```bash
#!/bin/bash

 emapper.py \
    --annotate_hits_table output_chunks/input_file.emapper.seed_orthologs \
    --no_file_comments \
    -o seed_metagenome_proteins \
    --output_dir output_annotation/ \
    --dbmem \
    --cpu 30 \
    --data_dir /mnt/vast/databases/eggnog
```

`split_annotation.sh` -

```bash
#!/usr/bin/env bash

infile="output_annotation/seed_metagenome_proteins.emapper.annotations"
outdir="output_annotation/individual_files"

mkdir -p "$outdir"

awk -v outdir="$outdir" '
BEGIN {
    # header cache and seen array are implicit
}

# Cache header lines (starting with #) and do not split them
/^#/ {
    header = header $0 ORS
    next
}

# Process only lines that look like your sample IDs
/^[A-Za-z0-9]+_[A-Za-z0-9]+_[^_]+_[^_]+_/ {
    line = $0

    # find position of 5th underscore from start
    pos = 0
    count = 0
    for (i = 1; i <= length(line); i++) {
        if (substr(line, i, 1) == "_") {
            count++
            if (count == 5) { pos = i; break }
        }
    }
    if (pos == 0) next

    # sample ID is everything up to (but not including) 5th underscore
    sample = substr(line, 1, pos - 1)

    # rest is everything after the 5th underscore
    rest   = substr(line, pos + 1)

    out = outdir "/" sample "_eggnog_annotation.tsv"

    # write header once per output file
    if (!(out in seen)) {
        printf "%s", header > out
        seen[out] = 1
    }

    print rest > out
}
' "$infile"
```

`rename_query_ID.py` -

```python
#!/usr/bin/env python3
"""
Script to replace contig node IDs in annotation file with extracted IDs from protein file.
The script extracts the ID value from protein headers (e.g., ID=100290_1) and uses it
to replace the corresponding NODE identifiers in the annotation file.

Usage:
    python replace_node_ids.py <annotation_file> <protein_file> <output_file>
"""

import sys
import re
from pathlib import Path

def extract_id_mapping(protein_file):
    """
    Extract mapping between full NODE identifiers and short IDs from protein file.

    Args:
        protein_file: Path to protein FASTA file

    Returns:
        Dictionary mapping full NODE_ID to short ID (e.g., '100290_1')
    """
    id_mapping = {}

    with open(protein_file, 'r') as f:
        for line in f:
            if line.startswith('>'):
                # Extract the full NODE identifier (first field)
                parts = line[1:].split()
                if parts:
                    full_node_id = parts[0]

                    # Extract the short ID from ID=value;
                    match = re.search(r'ID=([^;]+);', line)
                    if match:
                        short_id = match.group(1)
                        id_mapping[full_node_id] = short_id

    return id_mapping

def replace_ids_in_annotation(annotation_file, id_mapping, output_file):
    """
    Replace full NODE identifiers with short IDs in annotation file.

    Args:
        annotation_file: Path to input annotation file
        id_mapping: Dictionary mapping full NODE_ID to short ID
        output_file: Path to output annotation file
    """
    replaced_count = 0
    total_lines = 0

    with open(annotation_file, 'r') as infile, open(output_file, 'w') as outfile:
        for line in infile:
            total_lines += 1
            # Split line to get first column (NODE identifier)
            parts = line.split('	', 1)

            if len(parts) >= 1:
                node_id = parts[0]

                # Replace if mapping exists
                if node_id in id_mapping:
                    new_id = id_mapping[node_id]
                    if len(parts) == 2:
                        new_line = f"{new_id}	{parts[1]}"
                    else:
                        new_line = f"{new_id}"
                    outfile.write(new_line)
                    replaced_count += 1
                else:
                    # Write original line if no mapping found
                    outfile.write(line)
            else:
                outfile.write(line)

    return replaced_count, total_lines

def main():
    if len(sys.argv) != 4:
        print("Usage: python replace_node_ids.py <annotation_file> <protein_file> <output_file>")
        print("Example:")
        print("python replace_node_ids.py annotations.txt proteins.faa annotations_renamed.txt")
        sys.exit(1)

    annotation_file = sys.argv[1]
    protein_file = sys.argv[2]
    output_file = sys.argv[3]

    # Check input files exist
    if not Path(annotation_file).exists():
        print(f"Error: Annotation file '{annotation_file}' not found")
        sys.exit(1)

    if not Path(protein_file).exists():
        print(f"Error: Protein file '{protein_file}' not found")
        sys.exit(1)

    print("Extracting ID mappings from protein file...")
    id_mapping = extract_id_mapping(protein_file)
    print(f"Found {len(id_mapping)} ID mappings")

    print("Replacing IDs in annotation file...")
    replaced_count, total_lines = replace_ids_in_annotation(
        annotation_file, id_mapping, output_file
    )

    print(f"Completed!")
    print(f"Total lines processed: {total_lines}")
    print(f"IDs replaced: {replaced_count}")
    print(f"Output written to: {output_file}")

if __name__ == "__main__":
    main()
```

`rename_IDs_script.sh` -

```bash
#!/bin/bash

for i in *tsv
do
	sample=$(basename $i "_eggnog_annotation.tsv")

	python3 ./rename_query_ID.py $i ${sample}_proteins_nr.fasta renamed_files/${sample}_eggnog_annotation_renamed.tsv
done
```

## 13. Calculating gene abundance

Okay, so now that we have gene/protein annotations, we can calculate their abundances in our sample. For this analysis, we need gff files, quality trimmed reads, and contigs. We start by mapping the reads back to the contigs. Then, we will use htseq-count to count the number of reads mapped to each gene (this step takes gff file produced by prodigal/metaeuk as input). Then, at last, we will normalize the gene counts as longer genes will have higher mapping % and higher depth samples will have higher mapping rate.

Base directory - `/mnt/vast/projects/SEED/analyses/15_bowtie`

Commands used -
```bash
# build index for each contig
./build_index.sh

# map
./mapping_script.sh

# convert to sorted bam
./convert_sam_to_bam.sh

# okay so now that we have sorted bam files we are ready to count the number of reads mapped to each gene using htseq count, we need gff files

# ------------
# prepare gff files for htseq analysis
# ------------

mkdir -p input/gff_files
cd input/gff_files
# soft link the gff files here

# here to run htseq, we'll have to make some changes to our gff file very carefully
# add "##gff-version 3" a header
bash add_header.sh

# also to have the same attribute across metaeuk and prodigal annotations, remove the string "Target_"
./replace_attr.sh

# ------------
# gff files are ready for htseq
# ------------
./htseq_script.sh

# --------------
# normalization process TPM - need gene length and avg read length
# --------------

# get gene lengths from gff file
./get_gene_lengths.sh

# get average read length, go to reads dir and run
seqkit stats -T *R1*gz > seqkit_stats.tsv
tail -n +2 seqkit_stats.tsv | awk -F'\t' 'NR==1 || NR>1 {OFS="\t"; print $1, $7}' | sed 's/_decontam_R1.fastq.gz//g' > avg_read_length.tsv

# get TPM values
./tpm_counts.sh

# after more than a month of fighting with this, we finally have TPM counts of every gene. These files will be used in further analysis to do differential testing.
```

`build_index.sh` -

```bash
#!/bin/bash

mkdir -p output/index

for i in input/contigs/*fasta
do
	sample=$(basename $i "_filtered_contigs.fasta")

	echo "processing $sample"

	bowtie2-build -t 10 $i output/index/${sample}_index
done
```

`mapping_script.sh` -

```bash
#!/bin/bash

mkdir -p output/mapping

for i in input/contigs/*fasta
do
	sample=$(basename $i "_filtered_contigs.fasta")
	fwd=input/reads/${sample}_decontam_R1.fastq.gz
	rvs=input/reads/${sample}_decontam_R2.fastq.gz

	echo "processing $sample"

	bowtie2 -p 16 \
		-x output/index/${sample}_index \
		-1 $fwd \
		-2 $rvs \
		-S output/mapping/${sample}.sam
done
```

`convert_sam_to_bam.sh` -

```bash
#!/bin/bash

for i in output/mapping/*sam
do
	sample=$(basename $i ".sam")

	samtools sort -@ 10 -o output/mapping/${sample}_sorted.bam -O bam $i
done
```


`add_header.sh` -

```bash
for f in *.gff3; do
  sample=$(basename $f _combined.gff3)
  echo "##gff-version 3" > "${sample}_htseq.gff3"
  cat "$f" >> "${sample}_htseq.gff3"
done
```

`replace_header.sh` -

```bash
for f in *htseq.gff3; do
  sed -i 's/Target_//g' "$f"
done
```

`htseq_count.sh` -

```bash
#!/bin/bash

mkdir -p output/htseq_counts

for i in output/mapping/*bam
do
	sample=$(basename $i _sorted.bam)
	gff=input/gff_files/${sample}_htseq.gff3

	echo "processing $sample"

	htseq-count -i ID -r pos -t CDS $i $gff > output/htseq_counts/${sample}_counts.txt
done
```

`get_gene_lengths.sh` -
```bash
#!/bin/bash

for i in input/gff_files/*htseq.gff3
do
	sample=$(basename $i "_htseq.gff3")

	grep "CDS" $i | cut -f4,5,9 | gawk '{print $3,$2-$1+1}' | tr ' ' '\t' | awk -F'\t' '{sub(/^    ID=/,"",$1); sub(/;.*/,"",$1); print $1 "\t" $2}' > output/gene_lengths/${sample}_gene_lengths.tsv
done
```

`tpm_counts.sh` -

```bash
while IFS=$'\t' read -r SAMPLE READ_LENGTH
do
    echo "Processing $SAMPLE with read length $READ_LENGTH"
    echo "Count file lines: $(wc -l < output/htseq_counts/${SAMPLE}_counts.txt)"
    echo "Gene length file lines: $(wc -l < output/gene_lengths/${SAMPLE}_gene_lengths.tsv)"
    
    python3 tpm_table.py \
        -n "$SAMPLE" \
        -c output/htseq_counts/${SAMPLE}_counts.txt \
        -i <(echo -e "$SAMPLE\t$READ_LENGTH") \
        -l output/gene_lengths/${SAMPLE}_gene_lengths.tsv > output/tpm_counts/${SAMPLE}.tpm
done < input/reads/avg_read_length.tsv
```

`tpm_table.py` -

```python
#!/usr/bin/env python
# coding: utf-8
from __future__ import print_function
"""A script to calculate TPM values for contigs or genes based on count files

TPM values are defined as in Wagner et al (Theory in Biosciences) 2012. 

      rg x rl x 10^6
TPM = --------------
        flg x T

rg: reads mapped to gene g
rl: read length
flg: feature length 
T: sum of rgxrl/flg for all genes
"""
import sys, pandas as pd, argparse, logging
logging.basicConfig(format='%(asctime)s %(message)s', level=logging.INFO)

def main(args):
    logging.info("Reading sample info")
    sample_info = pd.read_table(args.sample_info, header=None, index_col=0, names=['avg_read_len'])
    logging.info("Reading gene lengths")
    gene_lengths = pd.read_table(args.gene_lengths, header=None, index_col=0, names=['gene_id','gene_length'])

    df = pd.DataFrame()

    for fn, sample_name in zip(args.coverage_files, args.sample_names):
        logging.info("Calculating TPM for "+ sample_name)
        ## Read counts per gene for sample
        rg = pd.read_table(fn, index_col=0, header=None, names=['gene_id', 'count'])
        ## Intersect with genes in the gene length file
        rg = rg.loc[list(set(gene_lengths.index).intersection(set(rg.index)))]
        gene_lengths = gene_lengths.loc[list(rg.index)]
        ## Average read length for sample
        rl = sample_info.loc[sample_name,'avg_read_len']
        ## Calculate T for sample
        T = rl * rg['count'].divide(gene_lengths['gene_length']).sum()
        
        if T == 0:
            logging.warning(f"Sample {sample_name} has zero total mapped reads. Setting TPM to 0.")
            tpm = pd.Series(0, index=rg.index)
        else:
            ## Calculate TPM for sample
            tpm = ((1e6*rl)/float(T))*(rg['count'].divide(gene_lengths['gene_length']))
        
        ## Create dataframe
        TPM = pd.DataFrame(tpm, columns=[sample_name])
        ## Concatenate to results
        df = pd.concat([df, TPM], axis=1)
    
    ## Write to file
    df.to_csv(sys.stdout, sep='\t')
    logging.info("Done")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description = __doc__, 
            formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('-n', '--sample_names', nargs='*', 
            help="Sample names, in the same order as coverage_files")
    parser.add_argument('-c', '--coverage_files', nargs='*', 
            help="Coverage files with tab separated values: 'sequence id, count'")
    parser.add_argument('-i', '--sample_info', 
            help="Tab separated values 'sample_id', 'avg_read_length'")
    parser.add_argument('-l', '--gene_lengths',
            help="Gene lengths in a tsv file")
    args = parser.parse_args()
    main(args)
```

Output TPM files along with eggnog output are incorporated in R to do differential gene abundance analysis.