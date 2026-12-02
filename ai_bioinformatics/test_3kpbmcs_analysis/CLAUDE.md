# Project

This is a sandbox for me to explore how to use generative AI in bioinformatics analysis. 

## Python environment/packages 
All code for this project will be in Python, and make use of common biological analysis packages like numpy, pandas, scipy, h5py, scanpy, anndata, muon, etc. You will use a virtual environment that should have most of these packages installed and updated. It resides in a parent directory at 'C:/Users/CT/Documents/post_phd_training/omics_sandbox_venv/Scripts/'.

Before running any code here, make sure to activate the virtual environment with `. C:/Users/CT/Documents/post_phd_training/omics_sandbox_venv/Scripts/`

If a package you require is missing, or if there is a version mismatch, do not modify the environment on your own. Rather, raise the issue that a package might need to be added or updated.

## Coding style
- Use tab indentation
- Precede each step of a bioinformatics analysis workflow, no matter how many lines of code it takes up, with at least 1 line of comments explaining the steps in plain English
- Prefer using full words for variable names for easier interpretation later. It is still okay to use shorter versions of words ('max' versus 'maximum', 'out' versus 'output') and some shorthand as long the meaning can still be grasped easily.

## Scientific decision-making
- Ideally, parameters chosen for each tool being used are explained briefly.
- Any call made by you that pertains to the biology of the dataset must be supported by citations to primary literature, databases/tools, etc. NOT from your model's training data. 
	- I need to be able to verify where marker genes, pathways, and biological processes that are highlighted by your analysis come from, and if experimental data backs them up.
	- Primary literature can be cited as a URL within code as part of the comments.