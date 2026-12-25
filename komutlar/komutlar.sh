# Sonuçlar için klasör:
mkdir -p results/qc

# FastQC Çaliştirma işlemi:
fastqc -t 4 --outdir results/qc data/*.fastq.gz
# -t 4 means processsing 4 files at the same time
# --outdir means where to save it
# data/*.fastq.gz means every file in data that ends in .fastq.gz. should be checked!

# Elde edilen Raporları tek bir rapor haline getirmek için
multiqc results/qc -o results/qc

# MultiQC Raporunu açar
open results/qc/multiqc_report.html
# - Sequence Quality Histograms: Burada 30 ila 40 arasında olmalı...
# - GC content:
# --Green line: Normal --> İlk pik %44 civarı, ikinci pik %55 civarı... ikinci pik, birinci pikten birazcık küçük
# --Red line: Tumour --> İlk pik %44 civarı, ikinci pik ise %65 civarı... ikinci pik, birinci pikten çok daha büyük
# --YORUM: Tümör örneğinde daha fazla GC-okuması var!

# Indexing the reference!
# Index for samtools:
samtools faidx ref/hg19.chr5_12_17.fa

# Index for BWA:
bwa index ref/hg19.chr5_12_17.fa

# Hangi dosyalar oluşturuldu?
ls -lh ref

# Küçük indeksi check etmek için:
cat ref/hg19.chr5_12_17.fa.fai

# Normal Numuneyi Align etmek için:
bwa mem -t 8 -R "@RG\tID:normal\tSM:normal" ref/hg19.chr5_12_17.fa data/normal_R1.fastq.gz data/normal_R2.fastq.gz | samtools fixmate -m - results/normal.fixmate.bam
# -- bwa mem is the aligner, and -t 8 uses 8 processor threads
# -R labels the reads with a sample name: SM:normal
# Next come the reference, then R1 and R2. These are the two ends of the same DNA fragments, so BWA uses them together
# | sends the result straight to samtools, which avoids saving a huge SAM file
# fixmate -m adds information about each read's partner, which we need later to find duplicates. The - means "read from the pipe"

# Okumaları kromozom üzerindeki pozisyonlarına göre sort etmek:
samtools sort -@ 4 results/normal.fixmate.bam -o results/normal.sorted.bam

# Alignment nasıl olmuş kontrol etmek için:
samtools flagstat results/normal.sorted.bam

# Tümör numunesini align etmek için:
bwa mem -t 8 -R "@RG\tID:tumor\tSM:tumor" ref/hg19.chr5_12_17.fa data/tumor_R1.fastq.gz data/tumor_R2.fastq.gz | samtools fixmate -m - results/tumor.fixmate.bam

# Okumaları kromozom üzerindeki posisyonlarına göre sort etmek için:
samtools sort results/tumor.fixmate.bam -o results/tumor.sorted.bam

# Alignment nasıl olmuş kontrol etmek için:
samtools flagstat results/tumor.sorted.bam

# Cleaning the normal sample...
# Removing duplicates:
samtools markdup -r -f results/qc/normal.markdup.txt results/normal.sorted.bam results/normal.dedup.bam
# -r removes duplicates instead of only marking them, and -f saves the statistics to a file

# Keeping only confidently placed reads:
samtools view -b -q 20 results/normal.dedup.bam -o results/normal.bam
# -q 20 removes reads with MAPQ below 20. MAPQ 20 means about a 1% chance that the read is in the wrong place. -b saves the output as BAM

# Indexing the final BAM:
samtools index results/normal.bam

# Counting the READS after each stage:
samtools view -c results/normal.sorted.bam
samtools view -c results/normal.dedup.bam
samtools view -c results/normal.bam

# Cleaning the TUMOUR sample...
# Removing duplicates:
samtools markdup -r -f results/qc/tumor.markdup.txt results/tumor.sorted.bam results/tumor.dedup.bam

# Keeping only confidently placed reads:
samtools view -b -q 20 results/tumor.dedup.bam -o results/tumor.bam

# Indexing the final BAM:
samtools index results/tumor.bam

# Counting the READS after each stage:
samtools view -c results/tumor.sorted.bam
samtools view -c results/tumor.dedup.bam
samtools view -c results/tumor.bam


# PC'de yer olmadığı için, ara dosyaları siliniyor:
rm results/normal.fixmate.bam results/tumor.fixmate.bam

# Creating the pileup:
samtools mpileup -q 20 -f ref/hg19.chr5_12_17.fa results/normal.bam results/tumor.bam > results/nt.mpileup

# 2 SAMPLE'ın karşılaştırması:
varscan somatic results/nt.mpileup results/somatik --mpileup 1 --output-vcf 1
# results/somatik aslında OUTPUT
# --mpileup 1 diyor ki her iki SAMPLE da bir dosyada.
# --output-vcf 1 ise sonucu VCF olarak kayııt ediyor

# Varyantları tipine göre AYIRMA:
varscan processSomatic results/somatik.snp.vcf
varscan processSomatic results/somatik.indel.vcf


# Studying the VCF
# SNP'leri saymak
grep -c "SS=1" results/somatik.snp.vcf
grep -c "SS=2" results/somatik.snp.vcf
grep -c "SS=3" results/somatik.snp.vcf

# High confidence somatik SNP'leri listelemek:
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%FREQ]\n' results/somatik.snp.Somatic.hc.vcf

# High confidence İNDEL'leri listelemek:
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%FREQ]\n' results/somatik.indel.Somatic.hc.vcf

#SnpEff kullanarak bu gen ne geni ve proteine ne yapar?
snpEff -Xmx4g -stats results/qc/snpeff_snp.html hg19 results/somatik.snp.Somatic.hc.vcf > results/somatik.snp.ann.vcf
# -Xmx4g: 4 GB Ram kullan
# -stats: özet raporu kaydet
# hg19 : Genom versiyonu, referans ile aynı olmalı
# ... .hc.vcf: Input:  41 SNPs
# > ... .ann.vcf: Output: the same SNPs with gene information added

# Proteine etki eden/ değiştiren SNP'leri göstermek:
grep -v "^#" results/somatik.snp.ann.vcf | grep -E "HIGH|MODERATE" | cut -f1,2,4,5,8 | cut -d"|" -f1-4,11
# grep -v "^#": Başlıkları geç
# grep -E "HIGH|MODERATE": Protein üzerinde önemli etkileri olan varyantları tut
# cut -f1,2,4,5,8: Kromozomu, pozisyonunu, referansını, yeni bazları ve bilgi bölümünü TUT
# cut -d"|" -f1-4,11: Anotasyondan gelen bilgiler


#SnpEff kullanarak bu gen ne geni ve proteine ne yapar? İNDEL için:
snpEff -Xmx4g -stats results/qc/snpeff_indel.html hg19 results/somatik.indel.Somatic.hc.vcf > results/somatik.indel.ann.vcf

# Proteine etki eden/ değiştiren İNDEL'leri göstermek:
grep -v "^#" results/somatik.indel.ann.vcf | grep -E "HIGH|MODERATE" | cut -f1,2,4,5,8 | cut -d"|" -f1-4,11


# SAVING THE CANDIDATES:
grep -v "^#" results/somatik.snp.ann.vcf | grep -E "HIGH|MODERATE" | cut -f1,2,4,5,8 | cut -d"|" -f1-4,11 > results/aday_varyantlar.txt

# showıng how many candidates there are:
wc -l results/aday_varyantlar.txt