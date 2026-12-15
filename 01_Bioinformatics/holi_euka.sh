#####Eukaryotic pipeline: Holi ######################
#Core commands used for bioinformatic processing.
#During analysis, these commands were executed across samples in loops via SLURM (sbatch).

SAMPLE="sample_id"
DB= "reference_db"
#1.Adapter trimming and quality filtering of raw demultiplexed reads 
fastp  -i ${SAMPLE}_R1.fastq.gz -I ${SAMPLE}_R2.fastq.gz -m --merged_out ${SAMPLE}.trim.fastq -V --detect_adapter_for_pe -D --dup_calc_accuracy 5 -g -x -q 30 -e 25 -l 30 -y -c -p -h ${i}.fastp.report.html -w 8

#deduplication
vsearch --fastx_uniques ${SAMPLE}.trim.fastq --fastqout ${SAMPLE}.trim.vs.fastq --minseqlength 30 --strand both
read_count=\$(( \$(wc -l < ${SAMPLE}.trim.vs.fastq) / 4 ))
echo "${SAMPLE},\$read_count" >> vsearch.counts.csv

#filter low complexity reads
sga preprocess --dust-threshold=4 -m 30 ${SAMPLE}.trim.vs.fastq -o ${SAMPLE}.trim.vs.d4.fastq
read_count=\$(( \$(wc -l < ${SAMPLE}.trim.vs.d4.fastq) / 4 ))
echo "${SAMPLE},\$read_count" >> sga.counts.csv
gzip ${SAMPLE}.trim.vs.d4.fastq

#summary output
paste -d ',' \
  <(ls *html | cut -f1 -d"." ) \
  <(grep 'sequencing' *html | cut -f5 -d">" | cut -f1 -d"<" | awk 'NR % 2 == 1') \
  <(grep 'duplication rate' *html | cut -f5 -d">" | cut -f1 -d"%") \
  <(grep 'total reads' *html | cut -f5 -d">" | cut -f1 -d"<" | awk 'NR % 2 == 1') \
  <(grep 'total reads' *html | cut -f5 -d">" | cut -f1 -d"<" | awk 'NR % 2 == 0') \
  <(grep 'reads too short' *html | cut -f5 -d">" | cut -f1 -d"<" | cut -f2 -d"(" | cut -f1 -d"%" ) \
  <(grep 'low complexity' *html | cut -f5 -d">" | cut -f1 -d"<" | cut -f2 -d"(" | cut -f1 -d"%") \
  <(grep 'low quality' *html | cut -f5 -d">" | cut -f2 -d"(" | cut -f1 -d"%" ) \
  <(grep 'GC content' *html | cut -f5 -d">" | cut -f1 -d"<" | awk 'NR % 2 == 0') \
  <(grep 'Insert size peak' *html | cut -f5 -d">" | cut -f1 -d"<" ) \
  <(cut -d',' -f1 vsearch.counts.csv) \
  <(cut -d',' -f2 vsearch.counts.csv) \
  >> data.summary.output.csv

#2. Microbial pre-filtering
#mapping against curated microbial database
bowtie2 --threads 11 -x $DB -k 1000 -D 15 -R 2 -N 1 -L 22 -i S,1,1.15 --np 1 --mp '1,1' --rdg '0,1' --rfg '0,1' --score-min 'L,0,-0.1' --mm --no-unal -U ${SAMPLE}.fq.gz | samtools view -bS - > /path_to_bam_files/${SAMPLE}.${DB}.bam

#sorting bam files
samtools sort -@ 12 -m 20G -o ${SAMPLE}.sort.bam ${SAMPLE}.${DB}.bam

#find unique read IDs assigned to Bacteria, Archaea, or Viruses
getRTax --bam ${SAMPLE}.sort.bam -T /path_to_folder/hires-organelles-viruses-smags.tax.tsv -r '{\"domain\":[\"d__Bacteria\", \"d__Archaea\", \"d__Viruses\"]}' --threads 10 --unique --only-read-ids -p ${SAMPLE}.bact_reads.txt
zcat ${SAMPLE}.bact_reads.txt* > ${SAMPLE}.bact_reads_all.txt

#3. Eukaryotic mapping against each reference database
bowtie2 -k 1000 -t -x $DB -U ${SAMPLE}.fq.gz --no-unal --threads 12  | samtools view -bS - > /path_to_bam_files/${SAMPLE}.${DB}.bam
#sorting and merging bam files from multipe competitive mapping
samtools sort -@ 12 -m 20G -o ${SAMPLE}.sort.bam ${SAMPLE}.${DB}.bam
samtools merge -n -f ${SAMPLE}.merged.sam.gz ${SAMPLE}.*.sort.bam -@ 10
#compress header
/metaDMG-cpp/misc/compressbam --threads 20 --input ${SAMPLE}.merged.sam.gz --output ${SAMPLE}.comp.bam &> ${SAMPLE}.merged.compressed.log.txt

#4.Extract microbial reads from eukaryotic bam files
samtools view -h ${SAMPLE}.comp.bam | grep -v -F -f ${SAMPLE}.bact_reads_all.txt | samtools view -@ 10 -b -o ${SAMPLE}.no_bact.bam

#5.Taxonomic classification and damage estimation with metaDMG
#lca
/metaDMG-cpp/metaDMG-cpp lca \
  --names /path_to_folder/NCBI_Taxonomy_updated2025/names.dmp \
  --nodes /path_to_folder/NCBI_Taxonomy_updated2025/nodes.dmp \
  --acc2tax /path_to_folder/NCBI_Taxonomy_updated2025/combined_acc2tax2025.txt.gz \
  --sim_score_low 0.95 --sim_score_high 1.0 --how_many 15 --weight_type 1 --lca_rank family \
  --fix_ncbi 0 --threads 8 --filtered_acc2tax ${SAMPLE}.comp.no_bact.filtered.acc2tax \
  --bam ${SAMPLE}.no_bact.bam \
  --out_prefix ${SAMPLE}.comp.no_bact

#damage estimates
/metaDMG-cpp/metaDMG-cpp dfit \
  ${SAMPLE}.comp.no_bact.bdamage.gz --threads 6 \
  --names /path_to_folder/NCBI_Taxonomy_updated2025/names.dmp \
  --nodes /path_to_folder/NCBI_Taxonomy_updated2025/nodes.dmp \
  --showfits 2 --nopt 10 --nbootstrap 20 --doboot 1 --seed 1234 --lib ds \
  --out_prefix ${SAMPLE}.comp.no_bact

#aggregation
/metaDMG-cpp/metaDMG-cpp aggregate \
  ${SAMPLE}.comp.no_bact.bdamage.gz \
  --names /path_to_folder/NCBI_Taxonomy_updated2025/names.dmp \
  --nodes /path_to_folder/NCBI_Taxonomy_updated2025/nodes.dmp \
  --lcastat ${SAMPLE}.comp.no_bact.stat.gz \
  --dfit ${SAMPLE}.comp.no_bact.dfit.gz \
  --out_prefix ${SAMPLE}.comp.no_bact.agg

#aggregate all metaDMG output files per each sample into one table
#define header for final output table
header_file="SAMPLE1.comp.no_bact.agg.stat"

#get the header
header=$(head -n 1 "$header_file")

#add the header to the concatenated file
echo -e "filename\t$header" > concatenated_metaDMG_AU24.tsv

for file in SAMPLE1.comp.no_bact.agg.stat \
SAMPLE2.comp.no_bact.agg.stat \
SAMPLE3.comp.no_bact.agg.stat #add all sample names
do
    tail -n +2 "$file" | while read -r line; do
        echo -e "$file\t$line" >> concatenated_metaDMG_AU24.tsv
    done
done

