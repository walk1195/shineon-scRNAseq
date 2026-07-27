# ShineOn Suspicion (SOS) Test: scRNAseq analysis of FACS isolated cells

## Background
The ShineOn Suspicion (SOS) test was designed to detect patterns of circulating cells in blood that are associated with increased risk of cancers (hemangiosarcoma and other) in healthy adult dogs.

Cells from blood samples of four dogs (three with splenic hemangiosarcoma and one with splenic histiocytic sarcoma) were stained for αvβ3, CD5, CD22, CD34, CD117, CD11b, and viability. Single live cells positive for αvβ3 (Q3) or CD34/CD117 (Q1) were sorted using a FACSAria after excluding CD5+, CD22+, and CD11b+ lineages (cells co-expressing αvβ3 and CD34/CD117 were insufficient for sorting and sequencing).

Cells were sequenced using the 10x Chromium 3' X platform. Samples were analyzed alongside additional scRNAseq datasets (see **Data Overview** below) to interrogate cellular identity and transcriptional function. Analysis code is documented in this repository.

## Data Overview

### Raw data:
The following datasets are included in analysis (all paths are to raw data / CellRanger output):

#### Project_039: Sorted non-WBC nucleated cells in blood, isolated from flow cytometry (_n=3_)
Path (MSI): `/projects/standard/modianoj/data_release/umgc/novaseq/200212_A00223_0320_BH2VMMDSXY/Modiano_Project_039/Analysis`
	
	DHSA 016 - abdominal hemangiosarcoma, tumor burden present
		DHSA_q1016
		DHSA_q3016
	
	DHSA 019 - hemangiosarcoma of the spleen, stage 2, previously removed, no detectable residual disease
		DHSA_q1019
		# No cells in Q3 to sequence


Neither dog had cells in Q2 for sequencing


#### Project_051: Whole sarcoma tumors and sorted cells (_n=4_)
Path (backup google drive): `data_delivery/2022-q2/220322_A00223_0798_BHYMMMDRXY/Modiano_Project_051-corrected_sample_names/Analysis/`



	DHSA 2101 - spleen hemangiosarcoma
		DHSA_2101_Q3Q4 # Q3 and Q4 cells combined (minimal Q3 cells)
		DHSA_2101_WT # Disaggregated tumor

	DHSA 2102 - splenic histiocytic sarcoma (myeloid)
		DHSA_2102_Q4 # Q4 cells
		DHSA_2102_WT # Disaggregated tumor


#### Project_053: 'Normal' spleen and osteosarcoma (_n=2_)
Path (backup google drive): `/data_delivery/2022-q1/220322_A00223_0798_BHYMMMDRXY/Modiano_Project_053/Analysis/`

	DHSA 2104 - "Non-tumor" spleen from a dog with non-angiogeneic/non-myogenic sarcoma of the spleen

		DHSA_2104 # Reactive spleen, no tumor evident

	DOS 2101 - textbook osteosarcoma
		DOS_2101 # Disaggregated tumor


#### Project_061 & Project_064: Normal WBC from lysed blood (_n=1_, _n=2_)
Path (MSI): `/projects/data/modianoj/shared/RIS_Analysis/scRNA_sarcoma/Cellranger_Output/CanFam4_Y/cellranger_.....`

		Modiano_061_K9_WBC_Dog_1_YP_GEX # WBCs remaining after red cell lysis, no sorting, 70% neutrophil, 20% lymphocyte
		Modiano_064_K9_WBC_141517 # leukocytes (lysed blood)
		Modiano_064_K9_WBC_1832517 # leukocytes (lysed blood)


*canFam4_Y mapped data: /projects/data/modianoj/shared/RIS_Analysis/scRNA_sarcoma/Cellranger_Output/CanFam4_Y/*

### Analyzed data:

Analyzed Seurat objects can currently be found here (not tracked):

`/projects/standard/modianoj/shared/walk1195/shineon/Objects/`

Effort to backup analyzed data is in progress.

## Project Structure

| Directory      | Description                                                                             									 |
| -------------- | ---------------------------------------------------------------------------------------- 								 |
| `README.md`    | Project overview and general directions (this file)                                          						     |
| `worklog.md`   | Documentation log of project work                                          						     |
| `Scripts/`     | All analysis scripts and code                                     			                   						   	 |
| `inputs/`      | Any input files; raw data is too large to track so currently this only contains .txt files listing sample IDs             |


## Contacts
- Lead Analyst: Grace Walker (walk1195@umn.edu, primary contact)
- PI: Dr Jaime Modiano (modiano@umn.edu)

