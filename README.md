# Miuul Final Projesi: Tümör–Normal Somatik Varyant Analizi

Enes Zeybek | Miuul Biyoinformatik Bootcamp | Aralık 2026

## Senaryo

**Senaryo 2 (Kanser).** Aynı hastanın tümör ve normal dokusuna ait çift uçlu (2 × 101 bp) okumalar kullanılarak 5, 12 ve 17. kromozomları kapsayan tümör–normal somatik varyant analizi yapılmıştır. Tüm adımlarda hg19 referansı kullanılmıştır.

**Veri:** Maier, W. (2019). Training data for 'Somatic variant calling' tutorial (Galaxy Training Material). Zenodo. https://doi.org/10.5281/zenodo.2582555 (CC BY 4.0)

## Platform

Analiz, macOS üzerinde komut satırında, `final` adlı conda ortamında yürütülmüştür. Görsel doğrulama için IGV-Web kullanılmıştır.

## Araç sürümleri

| Araç | Sürüm | Görevi |
|---|---|---|
| FastQC | 0.13.0 | Okumaların kalite kontrolü |
| MultiQC | 1.35 | Kalite raporlarının birleştirilmesi |
| BWA-MEM | 0.7.19 | Okumaların referans genoma hizalanması |
| samtools | 1.25 | Sıralama, PCR tekrarlarının çıkarılması, MAPQ filtresi, pileup |
| VarScan | 2.4.6 | Somatik varyant çağırma ve sınıflandırma |
| bcftools | 1.25 | VCF dosyalarının sorgulanması |
| SnpEff | 5.4c | Varyantların anotasyonu (hg19) |
| IGV-Web | – | Varyantların görsel doğrulaması |

## Adımların kısa özeti

1. **Kalite kontrol:** Okumalar FastQC ve MultiQC ile incelendi. Kalite yüksek, adaptör oranı %1'in altında olduğu için trimming yapılmadı.
2. **Hizalama:** Okumalar BWA-MEM ile hg19 referansına hizalandı ve konuma göre sıralandı.
3. **Temizleme:** PCR tekrarları ve MAPQ değeri 20'nin altındaki okumalar çıkarıldı.
4. **Varyant çağırma:** Normal ve tümör örnekleri VarScan `somatic` ile varsayılan ayarlarda karşılaştırıldı.
5. **Filtreleme:** VarScan `processSomatic` ile yüksek güvenilirlikli 41 somatik SNP ve 8 somatik indel seçildi.
6. **Anotasyon:** Varyantlar SnpEff ile anote edildi. 11 SNP'nin proteini değiştirdiği, indellerin ise protein düzeyinde etkisi olmadığı görüldü.
7. **Yorumlama:** Adaylar OncoKB ve cBioPortal ile değerlendirildi. COSMIC üyelik gerektirdiği için sorgulanamadı.
8. **Görsel doğrulama:** Üç driver adayı, tümör ve normal BAM dosyaları birlikte açılarak IGV'de kontrol edildi.

## Sonuç

| Gen | Varyant | Tümör VAF | OncoKB |
|---|---|---|---|
| APC | p.Gln1378* | %36,0 | Likely Oncogenic |
| KRAS | p.Gly12Val | %26,4 | Oncogenic (R1: setuksimab ve panitumumab direnci) |
| TP53 | p.Arg248Gln | %39,5 | Likely Oncogenic |

Bu üç driver adayı birlikte kolorektal kanserle uyumludur. Veri kaynağında klinik tanı belirtilmemiştir.

## Klasörler

| Klasör | İçerik |
|---|---|
| `komutlar/` | Analizde çalıştırılan komutlar |
| `results/` | VCF dosyaları ve aday varyant listesi (`aday_varyantlar.txt`) |
| `results/qc/` | FastQC, MultiQC ve SnpEff raporları |
| `gorseller/` | IGV, cBioPortal ve MultiQC ekran görüntüleri |
| `rapor/` | İki sayfalık onkolojik rapor (PDF ve Word) |

FASTQ, BAM, pileup ve referans dosyaları büyük oldukları için depoya eklenmemiştir.

## Kurulum, veri indirme ve ek komutlar

`komutlar/komutlar.sh` dosyasındaki adımlardan önce çalıştırılan komutlar:

```bash
mamba create -n final -c conda-forge -c bioconda samtools bcftools bwa varscan snpeff fastqc multiqc -y
conda activate final
snpEff download hg19
mkdir -p data ref
Z=https://zenodo.org/records/2582555/files
curl -fL -C - -o data/normal_R1.fastq.gz $Z/SLGFSK-N_231335_r1_chr5_12_17.fastq.gz
curl -fL -C - -o data/normal_R2.fastq.gz $Z/SLGFSK-N_231335_r2_chr5_12_17.fastq.gz
curl -fL -C - -o data/tumor_R1.fastq.gz $Z/SLGFSK-T_231336_r1_chr5_12_17.fastq.gz
curl -fL -C - -o data/tumor_R2.fastq.gz $Z/SLGFSK-T_231336_r2_chr5_12_17.fastq.gz
curl -fL -C - -o ref/hg19.chr5_12_17.fa.gz $Z/hg19.chr5_12_17.fa.gz
md5sum -c data.md5
gunzip ref/hg19.chr5_12_17.fa.gz
```

İndel sayıları:

```bash
grep -c "SS=1" results/somatik.indel.vcf
grep -c "SS=2" results/somatik.indel.vcf
grep -c "SS=3" results/somatik.indel.vcf
```

> Eğitim amaçlı hazırlanmıştır; tedavi kararı için kullanılamaz.
