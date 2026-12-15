###############Microbial pipeline####################
#1.Adapter trimming and quality control steps are the same as the holi.sh
#2.Mapping to microbial database
bowtie2 --threads 14 -x $DB -k 1000 -D 15 -R 2 -N 1 -L 22 -i S,1,1.15 --np 1 --mp '1,1' --rdg '0,1' --rfg '0,1' --score-min 'L,0,-0.1' --mm --no-unal -U ${SAMPLE}.fq.gz | samtools view -bS - > /path_to_bam_files/gtdb/${SAMPLE}.${DB}.bam

#sorting 
samtools sort -@ 12 -m 4G -n -o ${SAMPLE}.gtdb.sort.bam ${SAMPLE}.${DB}.bam

#3.Filtering bam files
filterBAM reassign --bam ${SAMPLE}.gtdb.sort.bam -t 10 -i 1 -A 92 -m 60G -n 3 --scale 0.001 --reference-lengths /path_to_folder/misc/genomes.len.map -o ${SAMPLE}.gtdb.reassign.bam &> ${SAMPLE}.gtdb.reassign.log.txt

filterBAM filter \
      -e 0.6 -m 60G -t 10 -n 3 -A 92 -a 94 -N --reference-lengths /path_to_folder/misc/genomes.len.map \
      --bam ${SAMPLE}.gtdb.reassign.bam \
      --stats ${SAMPLE}.gtdb.reassign.stats.tsv.gz \
      --stats-filtered ${SAMPLE}.gtdb.stats-filtered.tsv.gz \
      --bam-filtered ${SAMPLE}.gtdb.filtered.bam

filterBAM lca --bam ${SAMPLE}.gtdb.filtered.bam -p ${SAMPLE}.lca -t 12 --lca-rank genus \
--reference-lengths /path_to_folder/misc/genomes.len.map\
--nodes /hires-organelles-viruses-smags/pkg/taxonomy/nodes.dmp \
--names /hires-organelles-viruses-smags/pkg/taxonomy/names.dmp \
--acc2taxid /hires-organelles-viruses-smags/pkg/taxonomy/acc2taxid.map.gz \
--lca-summary lca.summary.tsv -m 10G --stats ${SAMPLE}.gtdb.stats-filtered.tsv.gz

#5.Taxonomic classification and damage estimation with metaDMG
#lca
/metaDMG-cpp/metaDMG-cpp lca --bam ${SAMPLE}.gtdb.filtered.bam --threads 8 \
--nodes /hires-organelles-viruses-smags/pkg/taxonomy/nodes.dmp \
--names /hires-organelles-viruses-smags/pkg/taxonomy/names.dmp \
--acc2tax /hires-organelles-viruses-smags/pkg/taxonomy/acc2taxid.map.gz \
--fix_ncbi 0 --how_many 25 --sim_score_low 0 --sim_score_high 1.0 --weight_type 1 \
--edit_dist_min 0 --edit_dist_max 10000 --lca_rank genus --min_length 30 --out_prefix ${SAMPLE}.filtered 

#damage estimates
/metaDMG-cpp/metaDMG-cpp dfit ${SAMPLE}.filtered.bdamage.gz --threads 8 \
--nodes /hires-organelles-viruses-smags/pkg/taxonomy/nodes.dmp \
--names /hires-organelles-viruses-smags/pkg/taxonomy/names.dmp \
--nopt 5 --showfits 2 --seed 1234 --nbootstrap 20 --doboot 1 --lib ds --out_prefix ${SAMPLE}.filtered

#aggregation
/metaDMG-cpp/metaDMG-cpp aggregate \
  ${SAMPLE}.filtered.bdamage.gz \
  --names /hires-organelles-viruses-smags/pkg/taxonomy/names.dmp \
  --nodes /hires-organelles-viruses-smags/pkg/taxonomy/nodes.dmp  \
  --lcastat ${SAMPLE}.filtered.stat.gz \
  --dfit ${SAMPLE}.filtered.dfit.gz \
  --out_prefix ${SAMPLE}.filtered.agg
