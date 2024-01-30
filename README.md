# Machine learning models to classify inhibitors and noninhibitors for seven major human liver CYP450 isoforms 
* The selected enzymes were: CYP1A2, CYP2A6, CYP2B6, CYP2C9, CYP2C19, CYP2D6, and CYP3A4.
* The machine learning framework developed comprises of 5 algorithms which produces the final prediction based on majority-vote.
* The selected algorithms were: Bagged Trees, Random Forest, Stochastic Gradient Boosting, XGBoost-linear and XGBoost-tree based.
* Data used for training -> PubChem AID: 1851 (CYP1A2, CYP2C9, CYP2C19, CYP2D6, and CYP3A4); CHEMBL5282 (CYP2A6) and CHEMBL4729(CYP2B6).
* Data used for testing -> PubChem AID: 410 (CYP1A2); PubChem AID: 883 (CYP2C9); PubChem AID: 899 (CYP2C19); PubChem AID: 891 (CYP2D6); PubChem AID: 884 (CYP3A4); CHEMBL5282 (CYP2A6)-20% and CHEMBL4729(CYP2B6)-20%
* Compounds labeling:
* Compounds preprocessing:
  * Input format SMILES
  * 200 < MW < 600 Da
  * Salts removal
  * Duplicates removal
  * Convert to 3D (from SMILES to SDF)
  * Add polar hydrogens (pH = 7.4)
  * Software: OpenBabel
* Feature generation:
  * Molecular Fingerprints: FP4; MACCS; E-state; PubChem; ECFP; Standard; Graph.
  * Molecular Descriptors: 2D and 3D
  * Interaction Descriptors: PLEC
  * Software: Rcdk, Rcpi, Auto Dock tols, ODDT
