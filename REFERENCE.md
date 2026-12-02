# Preprocessed reference data

### UK Biobank reference in LAVA binary LD format, version 1.1 (requires LAVA v0.1.5 or up)

**Recommended for European ancestry analyses.** LD is computed from 100,000 unrelated individuals of European ancestry from the [UK Biobank](https://www.ukbiobank.ac.uk/), up to a distance of 10 megabases for each SNP. Total filesize is 15 Gb (unzipped), stored per chromosome. Note that the LAVA binary LD file format is unrelated to the LDSTORE .bcor file format. 

Files can be downloaded from the Zenodo record [here](https://zenodo.org/records/24718541), or using the following command line `wget` commands.

```
wget https://zenodo.org/records/24718541/files/lava-ukb-v1.1_chr1-2.zip?download=1 -O lava-ukb-v1.1_chr1-2.zip
wget https://zenodo.org/records/24718541/files/lava-ukb-v1.1_chr3-4.zip?download=1 -O lava-ukb-v1.1_chr3-4.zip
wget https://zenodo.org/records/24718541/files/lava-ukb-v1.1_chr5-6.zip?download=1 -O lava-ukb-v1.1_chr5-6.zip
wget https://zenodo.org/records/24718541/files/lava-ukb-v1.1_chr7-9.zip?download=1 -O lava-ukb-v1.1_chr7-9.zip
wget https://zenodo.org/records/24718541/files/lava-ukb-v1.1_chr10-12.zip?download=1 -O lava-ukb-v1.1_chr10-12.zip
wget https://zenodo.org/records/24718541/files/lava-ukb-v1.1_chr13-16.zip?download=1 -O lava-ukb-v1.1_chr13-16.zip
wget https://zenodo.org/records/24718541/files/lava-ukb-v1.1_chr17-23.zip?download=1 -O lava-ukb-v1.1_chr17-23.zip
``` 

### 1,000 Genomes reference genotype data in PLINK format

Data is obtained from [1000 genomes](https://www.internationalgenome.org/data/), and has been cleaned and preprocessed, split by ancestry.
Note that as the sample size of the 1,000 Genomes cohorts is relatively small, larger genotype data sets of the same ancestry should be preferred if available. Files can be downloaded from the Zenodo record [here](https://zenodo.org/records/24716621).

