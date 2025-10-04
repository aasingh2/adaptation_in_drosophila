# Adaptation in *Drosophila suzukii*

This repository contains information from my S2 internship project at the University of Montpellier, titled:\
**"Characterizing the Genetic Architecture of host plant adaptation in the invasive fruit fly *Drosophila suzukii*, based on an Evolve and Resequence experiment"**

The aim of this project was to decipher the genetic basis of adaption to the host plant in the fruit fly *Drosophila suzukii* using a standard Evolve and Resequence approach. Experimental populations of Drosophila suzukii were maintained on 3 different fruit media (with several replicates per fruit) and whole genome pool-sequencing data had been produced for these populations at three distinct generations along the experiment (G0, G12 and G29). Variant calling and allele frequency estimation had been performed before the start of the internship and the objective of the intership was to provide a first analysis of allele frequency variations among lines and generations to identify the loci involved in the adaptation to each fruit.

The schematic below outlines the experimental design.

![](experimental_design.png)

The analysis was performed in R, using the following tools and approaches in statistics and population genomics :

-   principal component analysis

-   construction of population trees

-   effective population size estimation

-   detection of loci under positive selection, multiple test correction

-   the central part of these analyses dealt with the detection of loci under positive selection using time series allele frequency data, for which I used a recent extension of the Cochran-Mantel-Haenszel (CMH) allowing to account for genetic drift and pool-sequencing specificities.

The project was carried out at CPGB, Montpellier under the supervision of Mathieu Gautier and Simon Boitard, from March 2020 to June 2020.

## Repository Structure {#repository-structure}

This repository contains the following files:

#### G29vG12_and_G0vG12.R

This R scripts assimilated the dataset which was divided into 50 subdatasets for easy storage and performed the statistical analysis on the three generations

#### compute_cmh_ne.R

This R script computed the cmh statistic and conatins the code for plotting the manhattan plots to look at the snps involved in adaptation

#### Internship_report_Aakanksha_Singh.pdf and Internship_presentation_Aakanksha_singh.pdf

These are the Internship report and the defence presentation that can help summarise the project for a quick refernce.
