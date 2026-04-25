#0 check md5
find /NAS/lish/ATAC -type f -name "*.gz" -exec md5sum {} + > /NAS/lish/ATAC/MD5check.txt
rsync -avz -e "ssh -p 5348" lish@122.205.95.67:/NAS/lish/ATAC/*gz ./
find /share/home/shli24/OVX2025ATAC/data/rawdata -type f -name "*.gz" -exec md5sum {} + > /share/home/shli24/OVX2025ATAC/data/rawdata/MD5check.txt
#所有md5
find /share/home/shli24/OVX2025ATAC/data/rawdata -type f -name "MD5.txt" -exec cat {} + > all_md5.txt
#移动gz
find /share/home/shli24/OVX2025ATAC/data/rawdata -type f -name "*.gz" -exec mv -t /share/home/shli24/OVX2025ATAC/data/rawdata {} +
#1 fastp qualified 10min
module load arm/fastp/0.23.4
mkdir /share/home/shli24/OVX2025ATAC/code/001_clean
mkdir /share/home/shli24/OVX2025ATAC/data/clean_data
cd /share/home/shli24/OVX2025ATAC/data/rawdata
ls   *_1.fq.gz
for i in $(ls   *_1.fq.gz); do j=`basename $i`; echo '#!/bin/bash
#DSUB -n fastp_'"${j%%_1.fq.gz}"'
#DSUB -o fastp_'"${j%%_1.fq.gz}"'_%J.out
#DSUB -e fastp_'"${j%%_1.fq.gz}"'_%J.err
#DSUB -R 'cpu=2'
module load arm/fastp/0.23.4
fastp -i /share/home/shli24/OVX2025ATAC/data/rawdata/'"${j}"' -I /share/home/shli24/OVX2025ATAC/data/rawdata/'"${j%%_1.fq.gz}"'_2.fq.gz -o /share/home/shli24/OVX2025ATAC/data/clean_data/'"${j%%_1.fq.gz}"'_1_clean.fq.gz -O /share/home/shli24/OVX2025ATAC/data/clean_data/'"${j%%_1.fq.gz}"'_2_clean.fq.gz' --detect_adapter_for_pe --qualified_quality_phred 20 --length_required 20 --cut_tail  > /share/home/shli24/OVX2025ATAC/code/001_clean/fastp_${j%%_1.fq.gz}.sh
done
cd /share/home/shli24/OVX2025ATAC/code/001_clean
chmod +x *sh
for i in `ls *sh`;do dsub -s $i ;done

#2 bowtie2  2hour
wget https://ftp.ensembl.org/pub/release-115/fasta/mus_musculus/dna/Mus_musculus.GRCm39.dna.primary_assembly.fa.gz
gunzip Mus_musculus.GRCm39.dna.primary_assembly.fa.gz
#!/bin/bash 
#DSUB -n count 
#DSUB -o count_%J.out 
#DSUB -e count_%J.err 
#DSUB -R cpu=5
module load arm/bowtie2/2.5.4
bowtie2-build -f Mus_musculus.GRCm39.dna.primary_assembly.fa index115


mkdir /share/home/shli24/OVX2025ATAC/data/bam/
mkdir /share/home/shli24/OVX2025ATAC/code/002_bowtie2
cd /share/home/shli24/OVX2025ATAC/data/clean_data/
mkdir /share/home/shli24/OVX2025ATAC/log
for i in $(ls   *_1_clean.fq.gz); do j=`basename $i`; echo '#!/bin/bash
#DSUB -n bowtie2_'"${j%%_1_clean.fq.gz}"'
#DSUB -o bowtie2'"${j%%_1_clean.fq.gz}"'_%J.out
#DSUB -e bowtie2'"${j%%_1_clean.fq.gz}"'_%J.err
#DSUB -R 'cpu=4'
module load arm/bowtie2/2.5.4
module load arm/samtools/1.21
bowtie2 -p 4 --very-sensitive --no-mixed --no-discordant -x /share/home/shli24/db/GRCm39_bt2/index115 -1 /share/home/shli24/OVX2025ATAC/data/clean_data/'"${j}"' -2 /share/home/shli24/OVX2025ATAC/data/clean_data/'"${j%%_1_clean.fq.gz}"'_2_clean.fq.gz 2> /share/home/shli24/OVX2025ATAC/log/'"${j%%_1_clean.fq.gz}"'.bowtie2.log |samtools sort -@ 4 -o /share/home/shli24/OVX2025ATAC/data/bam/'"${j%%_1_clean.fq.gz}"'.bam' > /share/home/shli24/OVX2025ATAC/code/002_bowtie2/bowtie2_${j%%_1_clean.fq.gz}.sh
done

cd /share/home/shli24/OVX2025ATAC/code/002_bowtie2
chmod +x *sh
 for i in `ls *sh`;do dsub -s $i ;done

##2.2 比对后过滤 2min

cd /share/home/shli24/OVX2025ATAC/data/bam/
for i in $(ls   *.bam); do j=`basename $i`; echo '#!/bin/bash
#DSUB -n samtools_'"${j%%.bam}"'
#DSUB -o samtools_'"${j%%.bam}"'_%J.out
#DSUB -e samtools_'"${j%%.bam}"'_%J.err
#DSUB -R 'cpu=4'
module load arm/samtools/1.21
samtools view -@ 4 -b /share/home/shli24/OVX2025ATAC/data/bam/'"${j}"' -q 20 -o /share/home/shli24/OVX2025ATAC/data/bam/'"${j%%.bam}"'.q20.bam' > /share/home/shli24/OVX2025ATAC/code/002_bowtie2/samtools_${j%%.bam}.sh
done
cd /share/home/shli24/OVX2025ATAC/code/002_bowtie2
chmod +x samtools_*sh
for i in `ls samtools_*sh`;do dsub -s $i ;done

#3 sambamba 去重 30min
#deeptools bam2bw 转换格式

mkdir /share/home/shli24/OVX2025ATAC/code/003_sambamba
cd /share/home/shli24/OVX2025ATAC/data/bam/
for i in $(ls   *bam); do j=`basename $i`; echo '#!/bin/bash
#DSUB -n sambamba_'"${j%%.bam}"'
#DSUB -o sambamba_'"${j%%.bam}"'_%J.out
#DSUB -e sambamba_'"${j%%.bam}"'_%J.err
#DSUB -R 'cpu=4'
module load arm/sambamba/1.0.1
module load arm/deeptools/3.5.5
sambamba markdup -t 4 -r -p /share/home/shli24/OVX2025ATAC/data/bam/'"${j}"' /share/home/shli24/OVX2025ATAC/data/bam/'"${j%%.bam}"'.q20.rmdup.bam
bamCoverage -b /share/home/shli24/OVX2025ATAC/data/bam/'"${j%%.bam}"'.q20.rmdup.bam -o /share/home/shli24/OVX2025ATAC/data/bam/'"${j%%.bam}"'.q20.rmdup.bw --binSize 10 --normalizeUsing BPM -p 4' > /share/home/shli24/OVX2025ATAC/code/003_sambamba/sambamba_${j%%.bam}.sh
done
cd /share/home/shli24/OVX2025ATAC/code/003_sambamba
rm *.q20.sh
chmod +x *sh
for i in `ls *sh`;do dsub -s $i ;done

#4 call peak 

module load arm/macs3/3.0.2-py3.9
mkdir /share/home/shli24/OVX2025ATAC/data/macs3/
mkdir /share/home/shli24/OVX2025ATAC/code/004_macs3
cd /share/home/shli24/OVX2025ATAC/data/bam/
for i in $(ls   *.q20.rmdup.bam); do j=`basename $i`; echo '#!/bin/bash
#DSUB -n macs3_'"${j%%.q20.rmdup.bam}"'
#DSUB -o macs3_'"${j%%.q20.rmdup.bam}"'_%J.out
#DSUB -e macs3_'"${j%%.q20.rmdup.bam}"'_%J.err
#DSUB -R 'cpu=4'
module load arm/macs3/3.0.2-py3.9
macs3 callpeak -f BAMPE -t /share/home/shli24/OVX2025ATAC/data/bam/'"${j}"' -g mm -n '"${j%%.q20.rmdup.bam}"' --outdir /share/home/shli24/OVX2025ATAC/data/macs3/ --keep-dup all -q 0.05 --bdg --SPMR ' > /share/home/shli24/OVX2025ATAC/code/004_macs3/macs3_${j%%.q20.rmdup.bam}.sh
done
cd /share/home/shli24/OVX2025ATAC/code/004_macs3
chmod +x *sh
for i in `ls *sh`;do dsub -s $i ;done


#6 Frip
cd /share/home/shli24/OVX2025ATAC/data/macs3
echo -e "Sample,Total_Reads,Reads_in_Peaks,FRiP" > all.csv

# 遍历所有 bam 文件
for bam in /share/home/shli24/OVX2025ATAC/data/bam/*.q20.rmdup.bam
do
    # 提取样本名（去掉路径和后缀）
    sample=$(basename $bam .q20.rmdup.bam)

    # 对应 peak 文件
    peak=/share/home/shli24/OVX2025ATAC/data/macs3/${sample}_peaks.narrowPeak

    # 检查 peak 是否存在（避免报错）
    if [ ! -f "$peak" ]; then
        echo "WARNING: $peak not found, skip $sample"
        continue
    fi

    # total reads
    total=$(samtools view -c $bam)

    # reads in peaks（推荐稳版本）
    in_peak=$(bedtools bamtobed -i $bam | \
    bedtools intersect -u -a - -b $peak | wc -l)

    # 计算 FRiP
    frip=$(echo "scale=6; $in_peak/$total" | bc)

    # 写入 csv
    echo "$sample,$total,$in_peak,$frip" >> all.csv

    echo "$sample done"
done