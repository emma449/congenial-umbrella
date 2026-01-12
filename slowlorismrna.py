from Bio import SeqIO, Align, Entrez
from Bio.Blast import NCBIWWW, NCBIXML
import pandas as pd
import matplotlib.pyplot as plt
import numpy as numpy
import seaborn as sns

aligner = Align.PairwiseAligner()


aligner = Align.PairwiseAligner(match_score=1.0)



lorisrna_sequences = list(SeqIO.parse("slowlorisrna.fna", "fasta"))



compare_species = ["bennettsbrownlemur", "coquerelssifaka", "graymouselemur", "ringtailedlemur", "smallearedgalago"]


def findrna():
	target_lorisrna = [rna for rna in lorisrna_sequences if any(p.lower() in rna.description.lower() for p in proteins)]
	rna_dic = []
	for species in compare_species:
		rna_sequences = list(SeqIO.parse(f"{species}rna.fna", "fasta")) #i downloaded the fna files from NCBI
		target_rna = [rna for rna in rna_sequences if any(p.lower() in rna.description.lower() for p in proteins)]
		rna_dic.append({
			"species": species,
			"mrna sequences": target_rna
			})
	rna_frame = pd.DataFrame(rna_dic)
	return rna_frame


more_specific_names = ["HCFC1R1", "RABGEF1", "SCGB3A1", "SCGB1C1", "C1RL"] #secretoglobin and c1r proteins -- potentially involved in slow loris venom production. data for these proteins included in slow loris and ring-tailed lemur mRNA sequences.


def specificrna(rna_frame):
	similarity_dic = []

	for species in compare_species:
		rna_sequences = rna_frame.loc[rna_frame['species']==species, 'mrna sequences'].values[0]
		for name in more_specific_names:
			target_lorisrna = [rna for rna in lorisrna_sequences if (name).lower() in rna.description.lower()]
			target_rna = [rna for rna in rna_sequences if (name).lower() in rna.description.lower()]
			if target_lorisrna and target_rna:
				if len(target_lorisrna)>len(target_rna):
					short_list = target_rna
					long_list = target_lorisrna
				else:
					short_list = target_lorisrna
					long_list = target_rna
				for i in range(len(short_list)):
					similarity_dic.append({
						"species": species,
						"protein": name,
						"transcript variant": f"transcript variant X{i+1}",
						"comparison mrna length": len(target_rna[i].seq),
						"loris mrna length": len(target_lorisrna[i].seq),
						"score": aligner.score(short_list[i].seq, long_list[i].seq),
						"standardise": aligner.score(short_list[i].seq, long_list[i].seq)/len(target_lorisrna[i].seq)
						})
	frame = pd.DataFrame(similarity_dic)
	return frame


def map(frame):
	idx = list(frame["species"])
	cols = list(frame["protein"])
	print(frame["standardise"])
	heat_frame = frame.pivot_table(
		index="species",
		columns="protein",
		values="standardise",
        aggfunc="mean"
    )
	plt.figure(figsize=(10, 6))
	sns.clustermap(
		heat_frame,
		cmap="coolwarm",
		linewidths=0.3,
		annot=True
    )
	plt.show()



rna_frame = findrna()
frame = specificrna(rna_frame)
map(frame)
