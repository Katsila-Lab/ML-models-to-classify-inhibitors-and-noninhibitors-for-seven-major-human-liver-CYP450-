library(caret)
library(mltools)
library(caretEnsemble)
library(pROC)

# ========= Prepare TRAINING data =========
print('Training data loading')
# ==================== Inhibitors ====================
# ----- interaction fingerprints -----
ifps_inh=readRDS('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP3A4_inh_train.rds')
# get the indexes of the molecules that have no interaction fingerprint - not calculated due to docking error
ifps_inh_na_idx=which(is.na(ifps_inh$X))
# remove the NA rows if any
if(length(ifps_inh_na_idx)==0){ifps_inh=ifps_inh}else{ifps_inh=ifps_inh[-ifps_inh_na_idx,]}
ifps_inh=ifps_inh[,-c(1,2)]
# ----- descriptors ------
desc_inh=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Training/inhibitors/new_ids_descriptors.txt')
# remove the molecules that do not have interaction fingerprints so as the tables have equal dimensions 
if(length(ifps_inh_na_idx)==0){desc_inh=desc_inh}else{desc_inh=desc_inh[-ifps_inh_na_idx,]}
# ----- fp4 ----- 
fp4_inh=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Training/inhibitors/fingerprints/new_ids_fp4.txt')
if(length(ifps_inh_na_idx)==0){fp4_inh=fp4_inh}else{fp4_inh=fp4_inh[-ifps_inh_na_idx,]}
# ----- maccs -----
maccs_inh=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Training/inhibitors/fingerprints/new_ids_maccs.txt')
if(length(ifps_inh_na_idx)==0){maccs_inh=maccs_inh}else{maccs_inh=maccs_inh[-ifps_inh_na_idx,]}
# ----- estate -----
estate_inh=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Training/inhibitors/fingerprints/new_ids_estate.txt')
if(length(ifps_inh_na_idx)==0){estate_inh=estate_inh}else{estate_inh=estate_inh[-ifps_inh_na_idx,]}
# ----- pubchem -----
pubchem_inh=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Training/inhibitors/fingerprints/new_ids_pubchem.txt')
if(length(ifps_inh_na_idx)==0){pubchem_inh=pubchem_inh}else{pubchem_inh=pubchem_inh[-ifps_inh_na_idx,]}
# ----- extended -----
extended_inh=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Training/inhibitors/fingerprints/new_ids_extended.txt')
if(length(ifps_inh_na_idx)==0){extended_inh=extended_inh}else{extended_inh=extended_inh[-ifps_inh_na_idx,]}
# ----- standard -----
standard_inh=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Training/inhibitors/fingerprints/new_ids_standard.txt')
if(length(ifps_inh_na_idx)==0){standard_inh=standard_inh}else{standard_inh=standard_inh[-ifps_inh_na_idx,]}
# ----- graph -----
graph_inh=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Training/inhibitors/fingerprints/new_ids_graph.txt')
if(length(ifps_inh_na_idx)==0){graph_inh=graph_inh}else{graph_inh=graph_inh[-ifps_inh_na_idx,]}

# ==================== Noninhibitors ====================
# ----- inetraction fingerprints -----
ifps_non=readRDS('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP3A4_non_train.rds')
# get the indexes of the molecules that have no interaction fingerprint - not calculated due to docking error
ifps_non_na_idx=which(is.na(ifps_non$X))
# remove the NA rows if any
if(length(ifps_non_na_idx)==0){ifps_non=ifps_non}else{ifps_non=ifps_non[-ifps_non_na_idx,]}
ifps_non=ifps_non[,-c(1,2)]
# ----- descriptors ------
desc_non=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Training/noninhibitors/new_ids_descriptors.txt')
# remove the molecules that do not have interaction fingerprints so as the tables have equal dimensions 
if(length(ifps_non_na_idx)==0){desc_non=desc_non}else{desc_non=desc_non[-ifps_non_na_idx,]}
# ----- fp4 ----- 
fp4_non=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Training/noninhibitors/fingerprints/new_ids_fp4.txt')
if(length(ifps_non_na_idx)==0){fp4_non=fp4_non}else{fp4_non=fp4_non[-ifps_non_na_idx,]}
# ----- maccs -----
maccs_non=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Training/noninhibitors/fingerprints/new_ids_maccs.txt')
if(length(ifps_non_na_idx)==0){maccs_non=maccs_non}else{maccs_non=maccs_non[-ifps_non_na_idx,]}
# ----- estate -----
estate_non=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Training/noninhibitors/fingerprints/new_ids_estate.txt')
if(length(ifps_non_na_idx)==0){estate_non=estate_non}else{estate_non=estate_non[-ifps_non_na_idx,]}
# ----- pubchem -----
pubchem_non=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Training/noninhibitors/fingerprints/new_ids_pubchem.txt')
if(length(ifps_non_na_idx)==0){pubchem_non=pubchem_non}else{pubchem_non=pubchem_non[-ifps_non_na_idx,]}
# ----- extended -----
extended_non=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Training/noninhibitors/fingerprints/new_ids_extended.txt')
if(length(ifps_non_na_idx)==0){extended_non=extended_non}else{extended_non=extended_non[-ifps_non_na_idx,]}
# ----- standard -----
standard_non=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Training/noninhibitors/fingerprints/new_ids_standard.txt')
if(length(ifps_non_na_idx)==0){standard_non=standard_non}else{standard_non=standard_non[-ifps_non_na_idx,]}
# ----- graph -----
graph_non=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Training/noninhibitors/fingerprints/new_ids_graph.txt')
if(length(ifps_non_na_idx)==0){graph_non=graph_non}else{graph_non=graph_non[-ifps_non_na_idx,]}

# ============= SuperClasses =============
class=c(rep('inhibiotrs',dim(ifps_inh)[1]),rep('noninhibiotrs',dim(ifps_non)[1]) )
class=as.factor(class)

# ----- interaction fingerprints ------
super_ipfs=rbind(ifps_inh,ifps_non)
colnames(super_ipfs)=paste0('inter_',colnames(super_ipfs))
dataset_1=super_ipfs
# ----- descriptors ------
super_desc=rbind(desc_inh,desc_non) # 5756 x 316
super_desc=do.call(data.frame,lapply(super_desc, function(x) replace(x, is.infinite(x),NA)))
dataset_2=super_desc[ , apply(super_desc, 2, function(x) !any(is.na(x)))]
# ----- fp4 ----- 
super_fp4=rbind(fp4_inh,fp4_non)
colnames(super_fp4)=paste0('fp4_',colnames(super_fp4))
dataset_3=super_fp4
# ----- maccs -----
super_maccs=rbind(maccs_inh,maccs_non)
colnames(super_maccs)=paste0('maccs_',colnames(super_maccs))
dataset_4=super_maccs
# ----- estate -----
super_estate=rbind(estate_inh,estate_non)
colnames(super_estate)=paste0('estate_',colnames(super_estate))
dataset_5=super_estate
# ----- pubchem -----
super_pubchem=rbind(pubchem_inh,pubchem_non)
colnames(super_pubchem)=paste0('pubchem_',colnames(super_pubchem))
dataset_6=super_pubchem
# ----- extended -----
super_extended=rbind(extended_inh,extended_non)
colnames(super_extended)=paste0('exte_',colnames(super_extended))
dataset_7=super_extended
# ----- standard -----
super_standard=rbind(standard_inh,standard_non)
colnames(super_standard)=paste0('stand_',colnames(super_standard))
dataset_8=super_standard
# ----- graph -----
super_graph=rbind(graph_inh,graph_non)
colnames(super_graph)=paste0('graph_',colnames(super_graph))
dataset_9=super_graph

# # ------- mixed interaction fingeprints, descriptors & fingeprints --------
# ----- desciptors-fp4 ----- 
inter_desc_fp4=cbind(super_desc,super_fp4,super_ipfs)
# ----- desciptors-maccs -----
inter_desc_maccs=cbind(super_desc,super_maccs,super_ipfs)
# ----- desciptors-estate -----
inter_desc_estate=cbind(super_desc,super_estate,super_ipfs)
# ----- desciptors-pubchem -----
inter_desc_pubchem=cbind(super_desc,super_pubchem,super_ipfs)
# # ----- desciptors-extended ------
inter_desc_extended=cbind(super_desc,super_extended,super_ipfs)
# ----- desciptors-standard -----
inter_desc_standard=cbind(super_desc,super_standard,super_ipfs)
# ----- desciptors-graph -----
inter_desc_graph=cbind(super_desc,super_graph,super_ipfs)

# # ------- mixed  descriptors & fingeprints --------
# ----- desciptors-fp4 ----- 
desc_fp4=cbind(super_desc,super_fp4)
# ----- desciptors-maccs -----
desc_maccs=cbind(super_desc,super_maccs)
# ----- desciptors-estate -----
desc_estate=cbind(super_desc,super_estate)
# ----- desciptors-pubchem -----
desc_pubchem=cbind(super_desc,super_pubchem)
# # ----- desciptors-extended ------
desc_extended=cbind(super_desc,super_extended)
# ----- desciptors-standard -----
desc_standard=cbind(super_desc,super_standard)
# ----- desciptors-graph -----
desc_graph=cbind(super_desc,super_graph)

# ======== This pipemline runs only one time ========
# remove columns with at least one NA
# ----- interaction-desciptors-fp4 ----- 
dataset_10=inter_desc_fp4[ , apply(inter_desc_fp4, 2, function(x) !any(is.na(x)))]
# ----- interaction-desciptors-maccs -----
dataset_11=inter_desc_maccs[ , apply(inter_desc_maccs, 2, function(x) !any(is.na(x)))]
# ----- interaction-desciptors-estate -----
dataset_12=inter_desc_estate[ , apply(inter_desc_estate, 2, function(x) !any(is.na(x)))]
# ----- interaction-desciptors-pubchem -----
dataset_13=inter_desc_pubchem[ , apply(inter_desc_pubchem, 2, function(x) !any(is.na(x)))]
# # ----- interaction-desciptors-extended ------
dataset_14=inter_desc_extended[ , apply(inter_desc_extended, 2, function(x) !any(is.na(x)))]
# ----- interaction-desciptors-standard -----
dataset_15=inter_desc_standard[ , apply(inter_desc_standard, 2, function(x) !any(is.na(x)))]
# ----- interaction-desciptors-graph -----
dataset_16=inter_desc_graph[ , apply(inter_desc_graph, 2, function(x) !any(is.na(x)))]

# ----- interaction-desciptors-fp4 ----- 
dataset_17=desc_fp4[ , apply(desc_fp4, 2, function(x) !any(is.na(x)))]
# ----- interaction-desciptors-maccs -----
dataset_18=desc_maccs[ , apply(desc_maccs, 2, function(x) !any(is.na(x)))]
# ----- interaction-desciptors-estate -----
dataset_19=desc_estate[ , apply(desc_estate, 2, function(x) !any(is.na(x)))]
# ----- interaction-desciptors-pubchem -----
dataset_20=desc_pubchem[ , apply(desc_pubchem, 2, function(x) !any(is.na(x)))]
# # ----- interaction-desciptors-extended ------
dataset_21=desc_extended[ , apply(desc_extended, 2, function(x) !any(is.na(x)))]
# ----- interaction-desciptors-standard -----
dataset_22=desc_standard[ , apply(desc_standard, 2, function(x) !any(is.na(x)))]
# ----- interaction-desciptors-graph -----
dataset_23=desc_graph[ , apply(desc_graph, 2, function(x) !any(is.na(x)))]


# -------- filter data  -----------
# # remove features with low variance
low_var=function(input_data){
  #low_var=names(input_data[,-1])[nearZeroVar(input_data[,-1])]
  low_var=names(input_data)[nearZeroVar(input_data)]
  ix <- which(colnames(input_data) %in% low_var)
  new_data=input_data[,-ix]
  return(new_data)
}

low_var_dat_1=low_var(dataset_1)
low_var_dat_2=low_var(dataset_2)
low_var_dat_3=low_var(dataset_3)
low_var_dat_4=low_var(dataset_4)
low_var_dat_5=low_var(dataset_5)
low_var_dat_6=low_var(dataset_6)
low_var_dat_7=low_var(dataset_7)
low_var_dat_8=low_var(dataset_8)
low_var_dat_9=low_var(dataset_9)
low_var_dat_10=low_var(dataset_10)
low_var_dat_11=low_var(dataset_11)
low_var_dat_12=low_var(dataset_12)
low_var_dat_13=low_var(dataset_13)
low_var_dat_14=low_var(dataset_14)
low_var_dat_15=low_var(dataset_15)
low_var_dat_16=low_var(dataset_16)
low_var_dat_17=low_var(dataset_17)
low_var_dat_18=low_var(dataset_18)
low_var_dat_19=low_var(dataset_19)
low_var_dat_20=low_var(dataset_20)
low_var_dat_21=low_var(dataset_21)
low_var_dat_22=low_var(dataset_22)
low_var_dat_23=low_var(dataset_23)

# ------- select least correlated ------

low_cor=function(input_data){
  n=dim(input_data)[2]
  #SSD_Class_Labels=data.frame(Class=input_data$Class)
  correlationMatrix <- cor(input_data[,1:n]) # calculate correlation matrix
  highlyCorrelated <- findCorrelation(correlationMatrix, cutoff=0.75) # find attributes that are highly corrected (ideally >0.75)
  LOW_COR_feats= input_data[,-highlyCorrelated]
  # LOW_COR_feats= cbind(label_data,input_data[,-highlyCorrelated])
  # colnames(LOW_COR_feats)[1]='class'
  return(LOW_COR_feats)
}

low_cor_dat_1=low_cor(low_var_dat_1)
low_cor_dat_2=low_cor(low_var_dat_2)
low_cor_dat_3=low_cor(low_var_dat_3)
low_cor_dat_4=low_cor(low_var_dat_4)
low_cor_dat_5=low_cor(low_var_dat_5)
low_cor_dat_6=low_cor(low_var_dat_6)
low_cor_dat_7=low_cor(low_var_dat_7)
low_cor_dat_8=low_cor(low_var_dat_8)
low_cor_dat_9=low_cor(low_var_dat_9)
low_cor_dat_10=low_cor(low_var_dat_10)
low_cor_dat_11=low_cor(low_var_dat_11)
low_cor_dat_12=low_cor(low_var_dat_12)
low_cor_dat_13=low_cor(low_var_dat_13)
low_cor_dat_14=low_cor(low_var_dat_14)
low_cor_dat_15=low_cor(low_var_dat_15)
low_cor_dat_16=low_cor(low_var_dat_16)
low_cor_dat_17=low_cor(low_var_dat_17)
low_cor_dat_18=low_cor(low_var_dat_18)
low_cor_dat_19=low_cor(low_var_dat_19)
low_cor_dat_20=low_cor(low_var_dat_20)
low_cor_dat_21=low_cor(low_var_dat_21)
low_cor_dat_22=low_cor(low_var_dat_22)
low_cor_dat_23=low_cor(low_var_dat_23)

train_datasets=list(low_cor_dat_1,low_cor_dat_2,low_cor_dat_3,low_cor_dat_4,low_cor_dat_5,
                    low_cor_dat_6,low_cor_dat_7,low_cor_dat_8,low_cor_dat_9,low_cor_dat_10,
                    low_cor_dat_11,low_cor_dat_12,low_cor_dat_13,low_cor_dat_14,low_cor_dat_15,low_cor_dat_16,
                    low_cor_dat_17,low_cor_dat_18,low_cor_dat_19,low_cor_dat_20,low_cor_dat_21,low_cor_dat_22,low_cor_dat_23)

train_features=list(colnames(low_cor_dat_1),colnames(low_cor_dat_2),colnames(low_cor_dat_3),colnames(low_cor_dat_4),colnames(low_cor_dat_5),
                    colnames(low_cor_dat_6),colnames(low_cor_dat_7),colnames(low_cor_dat_8),colnames(low_cor_dat_9),colnames(low_cor_dat_10),
                    colnames(low_cor_dat_11),colnames(low_cor_dat_12),colnames(low_cor_dat_13),colnames(low_cor_dat_14),colnames(low_cor_dat_15),
                    colnames(low_cor_dat_16),colnames(low_cor_dat_17),colnames(low_cor_dat_18),colnames(low_cor_dat_19),colnames(low_cor_dat_20),
                    colnames(low_cor_dat_21),colnames(low_cor_dat_22),colnames(low_cor_dat_23)
)

#train_datasets=readRDS('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/train_datasets.rds')
saveRDS(train_datasets,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/train_datasets.rds')
saveRDS(train_features,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/train_features.rds')

train_features=readRDS('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/train_features.rds')
# ========= Prepare VALIDATION data =========
print('Validation data loading')
# ==================== Inhibitors ====================
# ----- interaction fingerprints ------
ifps_inh_test=readRDS('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP3A4_inh_val.rds')
# get the indexes of the molecules that have no interaction fingerprint - not calculated due to docking error
ifps_inh_test_na_idx=which(is.na(ifps_inh_test$X))
# remove the NA rows if any
if(length(ifps_inh_test_na_idx)==0){ifps_inh_test=ifps_inh_test}else{ifps_inh_test=ifps_inh_test[-ifps_inh_test_na_idx,]}
ifps_inh_test=ifps_inh_test[,-c(1,2)]
# ----- descriptors ------
desc_inh_test=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Validation/inhibitors/new_ids_descriptors.txt')
if(length(ifps_inh_test_na_idx)==0){desc_inh_test=desc_inh_test}else{desc_inh_test=desc_inh_test[-ifps_inh_test_na_idx,]}
# ----- fp4 ----- 
fp4_inh_test=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Validation/inhibitors/fingerprints/new_ids_fp4.txt')
if(length(ifps_inh_test_na_idx)==0){fp4_inh_test=fp4_inh_test}else{fp4_inh_test=fp4_inh_test[-ifps_inh_test_na_idx,]}
# ----- maccs -----
maccs_inh_test=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Validation/inhibitors/fingerprints/new_ids_maccs.txt')
if(length(ifps_inh_test_na_idx)==0){maccs_inh_test=maccs_inh_test}else{maccs_inh_test=maccs_inh_test[-ifps_inh_test_na_idx,]}
# ----- estate -----
estate_inh_test=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Validation/inhibitors/fingerprints/new_ids_estate.txt')
if(length(ifps_inh_test_na_idx)==0){estate_inh_test=estate_inh_test}else{estate_inh_test=estate_inh_test[-ifps_inh_test_na_idx,]}
# ----- pubchem -----
pubchem_inh_test=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Validation/inhibitors/fingerprints/new_ids_pubchem.txt')
if(length(ifps_inh_test_na_idx)==0){pubchem_inh_test=pubchem_inh_test}else{pubchem_inh_test=pubchem_inh_test[-ifps_inh_test_na_idx,]}
# ----- extended -----
extended_inh_test=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Validation/inhibitors/fingerprints/new_ids_extended.txt')
if(length(ifps_inh_test_na_idx)==0){extended_inh_test=extended_inh_test}else{extended_inh_test=extended_inh_test[-ifps_inh_test_na_idx,]}
# ----- standard -----
standard_inh_test=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Validation/inhibitors/fingerprints/new_ids_standard.txt')
if(length(ifps_inh_test_na_idx)==0){standard_inh_test=standard_inh_test}else{standard_inh_test=standard_inh_test[-ifps_inh_test_na_idx,]}
# ----- graph -----
graph_inh_test=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Validation/inhibitors/fingerprints/new_ids_graph.txt')
if(length(ifps_inh_test_na_idx)==0){graph_inh_test=graph_inh_test}else{graph_inh_test=graph_inh_test[-ifps_inh_test_na_idx,]}

# ==================== Noninhibitors ====================
# ----- inetraction fingerprints -----
ifps_non_test=readRDS('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP3A4_non_val.rds')
# get the indexes of the molecules that have no interaction fingerprint - not calculated due to docking error
ifps_non_test_na_idx=which(is.na(ifps_non_test$X))
# remove the NA rows if any
if(length(ifps_non_test_na_idx)==0){ifps_non_test=ifps_non_test}else{ifps_non_test=ifps_non_test[-ifps_non_test_na_idx,]}
ifps_non_test=ifps_non_test[,-c(1,2)]
# ----- descriptors ------
desc_non_test=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Validation/noninhibitors/new_ids_descriptors.txt')
if(length(ifps_non_test_na_idx)==0){desc_non_test=desc_non_test}else{desc_non_test=desc_non_test[-ifps_non_test_na_idx,]}
# ----- fp4 ----- 
fp4_non_test=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Validation/noninhibitors/fingerprints/new_ids_fp4.txt')
if(length(ifps_non_test_na_idx)==0){fp4_non_test=fp4_non_test}else{fp4_non_test=fp4_non_test[-ifps_non_test_na_idx,]}
# ----- maccs -----
maccs_non_test=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Validation/noninhibitors/fingerprints/new_ids_maccs.txt')
if(length(ifps_non_test_na_idx)==0){maccs_non_test=maccs_non_test}else{maccs_non_test=maccs_non_test[-ifps_non_test_na_idx,]}
# ----- estate -----
estate_non_test=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Validation/noninhibitors/fingerprints/new_ids_estate.txt')
if(length(ifps_non_test_na_idx)==0){estate_non_test=estate_non_test}else{estate_non_test=estate_non_test[-ifps_non_test_na_idx,]}
# ----- pubchem -----
pubchem_non_test=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Validation/noninhibitors/fingerprints/new_ids_pubchem.txt')
if(length(ifps_non_test_na_idx)==0){pubchem_non_test=pubchem_non_test}else{pubchem_non_test=pubchem_non_test[-ifps_non_test_na_idx,]}
# ----- extended -----
extended_non_test=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Validation/noninhibitors/fingerprints/new_ids_extended.txt')
if(length(ifps_non_test_na_idx)==0){extended_non_test=extended_non_test}else{extended_non_test=extended_non_test[-ifps_non_test_na_idx,]}
# ----- standard -----
standard_non_test=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Validation/noninhibitors/fingerprints/new_ids_standard.txt')
if(length(ifps_non_test_na_idx)==0){standard_non_test=standard_non_test}else{standard_non_test=standard_non_test[-ifps_non_test_na_idx,]}
# ----- graph -----
graph_non_test=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Validation/noninhibitors/fingerprints/new_ids_graph.txt')
if(length(ifps_non_test_na_idx)==0){graph_non_test=graph_non_test}else{graph_non_test=graph_non_test[-ifps_non_test_na_idx,]}

# ============= SuperClasses =============
class_test=c(rep('inhibiotrs',dim(ifps_inh_test)[1]),rep('noninhibiotrs',dim(ifps_non_test)[1]) )
class_test=as.factor(class_test)

# ----- interaction fongureprints ------
super_ifps_test=rbind(ifps_inh_test,ifps_non_test[,colnames(ifps_inh_test)]) 
colnames(super_ifps_test)=paste0('inter_',colnames(super_ifps_test))
dataset_1_test=super_ifps_test[,train_features[[1]] ]
# ----- descriptors ------
super_desc_test=rbind(desc_inh_test,desc_non_test[,colnames(desc_inh_test)]) 
#super_desc_test=cbind(class_test,super_desc_test)
super_desc_test=do.call(data.frame,lapply(super_desc_test, function(x) replace(x, is.infinite(x),NA)))
dataset_2_test=super_desc_test[,train_features[[2]] ]
# ----- fp4 ----- 
super_fp4_test=rbind(fp4_inh_test,fp4_non_test)
colnames(super_fp4_test)=paste0('fp4_',colnames(super_fp4_test))
dataset_3_test=super_fp4_test[,train_features[[3]]]
# ----- maccs -----
super_maccs_test=rbind(maccs_inh_test,maccs_non_test)
colnames(super_maccs_test)=paste0('maccs_',colnames(super_maccs_test))
dataset_4_test=super_maccs_test[,train_features[[4]]]
# ----- estate -----
super_estate_test=rbind(estate_inh_test,estate_non_test)
colnames(super_estate_test)=paste0('estate_',colnames(super_estate_test))
dataset_5_test=super_estate_test[,train_features[[5]]]
# ----- pubchem -----
super_pubchem_test=rbind(pubchem_inh_test,pubchem_non_test)
colnames(super_pubchem_test)=paste0('pubchem_',colnames(super_pubchem_test))
dataset_6_test=super_pubchem_test[,train_features[[6]]]
# ----- extended -----
super_extended_test=rbind(extended_inh_test,extended_non_test)
colnames(super_extended_test)=paste0('exte_',colnames(super_extended_test))
dataset_7_test=super_extended_test[,train_features[[7]]]
# ----- standard -----
super_standard_test=rbind(standard_inh_test,standard_non_test)
colnames(super_standard_test)=paste0('stand_',colnames(super_standard_test))
dataset_8_test=super_standard_test[,train_features[[8]]]
# ----- graph -----
super_graph_test=rbind(graph_inh_test,graph_non_test)
colnames(super_graph_test)=paste0('graph_',colnames(super_graph_test))
dataset_9_test=super_graph_test[,train_features[[9]]]

# # ------- mixed descriptors & fingeprints & interaction fingerprints--------
# ----- desciptors-fp4 ----- 
int_desc_fp4_test=cbind(super_desc_test,super_fp4_test, super_ifps_test)
dataset_10_test=int_desc_fp4_test[ ,train_features[[10]]]
# ----- desciptors-maccs -----
int_desc_maccs_test=cbind(super_desc_test,super_maccs_test,super_ifps_test)
dataset_11_test=int_desc_maccs_test[ ,train_features[[11]]]
# ----- desciptors-estate -----
int_desc_estate_test=cbind(super_desc_test,super_estate_test,super_ifps_test)
dataset_12_test=int_desc_estate_test[ , train_features[[12]]]
# ----- desciptors-pubchem -----
int_desc_pubchem_test=cbind(super_desc_test,super_pubchem_test,super_ifps_test)
dataset_13_test=int_desc_pubchem_test[ , train_features[[13]]]
# # ----- desciptors-extended ------
int_desc_extended_test=cbind(super_desc_test,super_extended_test,super_ifps_test)
dataset_14_test=int_desc_extended_test[ ,train_features[[14]]]
# ----- desciptors-standard -----
int_desc_standard_test=cbind(super_desc_test,super_standard_test,super_ifps_test)
dataset_15_test=int_desc_standard_test[ ,train_features[[15]]]
# ----- desciptors-graph -----
int_desc_graph_test=cbind(super_desc_test,super_graph_test,super_ifps_test)
dataset_16_test=int_desc_graph_test[ , train_features[[16]]]

# ----- desciptors-fp4 ----- 
desc_fp4_test=cbind(super_desc_test,super_fp4_test)
dataset_17_test=desc_fp4_test[ ,train_features[[17]]]
# ----- desciptors-maccs -----
desc_maccs_test=cbind(super_desc_test,super_maccs_test)
dataset_18_test=desc_maccs_test[ ,train_features[[18]]]
# ----- desciptors-estate -----
desc_estate_test=cbind(super_desc_test,super_estate_test)
dataset_19_test=desc_estate_test[ , train_features[[19]]]
# ----- desciptors-pubchem -----
desc_pubchem_test=cbind(super_desc_test,super_pubchem_test)
dataset_20_test=desc_pubchem_test[ , train_features[[20]]]
# # ----- desciptors-extended ------
desc_extended_test=cbind(super_desc_test,super_extended_test)
dataset_21_test=desc_extended_test[ ,train_features[[21]]]
# ----- desciptors-standard -----
desc_standard_test=cbind(super_desc_test,super_standard_test)
dataset_22_test=desc_standard_test[ ,train_features[[22]]]
# ----- desciptors-graph -----
desc_graph_test=cbind(super_desc_test,super_graph_test)
dataset_23_test=desc_graph_test[ , train_features[[23]]]

test_datasets=list(dataset_1_test,dataset_2_test,dataset_3_test,dataset_4_test,dataset_5_test,
                   dataset_6_test,dataset_7_test,dataset_8_test,dataset_9_test,dataset_10_test,
                   dataset_11_test,dataset_12_test,dataset_13_test,dataset_14_test,dataset_15_test,dataset_16_test,
                   dataset_17_test,dataset_18_test,dataset_19_test,dataset_20_test,dataset_21_test,dataset_22_test,dataset_23_test
                   
)

saveRDS(test_datasets,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/test_datasets_.rds')

print('data preparation has finished')

for (dataset_i in c(17:length(train_datasets))) { # dataset 5- zero columns-check
  
  train_dataset=cbind(class,train_datasets[[dataset_i]])
  test_dataset=cbind(class_test,test_datasets[[dataset_i]])
  colnames(test_dataset)[1]='class'
  
  print(paste0('preprocessing_dataset_',dataset_i))
  preprocessParams = preProcess(train_dataset[,-1], method=c("range"))
  
  # transform the dataset using the parameters
  Train_transformed = predict(preprocessParams,train_dataset[,-1])
  Train_transformed = cbind(class=train_dataset[,1],Train_transformed)
  Train_dataset=Train_transformed
  # shuffle data
  Train_dataset= data.frame(Train_dataset[sample(nrow(Train_dataset)),])
  
  Test_transformed = predict(preprocessParams, test_dataset[,-1])
  Test_transformed = cbind(class=test_dataset[,1],Test_transformed)
  Test_dataset =Test_transformed
  Test_dataset=na.omit(Test_dataset)
  
  # ------- initialize variables for storing results --------
  probabilities_mat_test_stack=data.frame()
  probabilities_mat_2_test_stack=list()
  testSet_labels_stack=factor()
  testSet_labels_2_stack=list()
  
  Final_ROC_results_prob_test_stack=list()
  Final_ROC_results_labels_test_stack=list()
  
  # ----- Create Table for Train Results ------
  # table for base models
  
  Results_Table_Base_train = matrix(data = 0 , nrow = 13 , ncol = 5 ) #'glmStepAIC','stepQDA','xgbDART','PRIM', 'adaboost','deepboost','xgbDART' 'SVM',
  colnames(Results_Table_Base_train) = c('RF','xgbLinear','xgbTree',
                                         'treebag','gbm') 
  rownames(Results_Table_Base_train)=c('Accuracy' , 'Kappa', 'Sens', 'Spec','Precision' , 'Recall','True Positive',
                                       'False Negative','False Positive','True Negative', 'F1','Matthews', 'AUC'  )
  # # table for stack models
  Results_Table_Stack_train = matrix(data = 0 , nrow = 13 , ncol = 4 ) #'glmStepAIC','stepQDA','xgbDART','PRIM', 'adaboost'
  colnames(Results_Table_Stack_train) = c('Stack-GLM','Stack-SVM','Stack-RF','Stack-XGBoost')#,'Stack-XGBoost','Stack-XGBoost.linear')
  rownames(Results_Table_Stack_train)=c('Accuracy' , 'Kappa', 'Sens', 'Spec','Precision' , 'Recall','True Positive',
                                        'False Negative','False Positive','True Negative', 'F1','Matthews','AUC')
  
  # ----- Create Table for Test Results ------
  # table for base models
  
  Results_Table_Base = matrix(data = 0 , nrow = 13 , ncol = 5 ) #'glmStepAIC','stepQDA','xgbDART','PRIM', 'adaboost','deepboost','xgbDART' 'SVM',
  colnames(Results_Table_Base) = c('RF','xgbLinear','xgbTree',
                                   'treebag','gbm') 
  rownames(Results_Table_Base)=c('Accuracy' , 'Kappa', 'Sens', 'Spec','Precision' , 'Recall','True Positive',
                                 'False Negative','False Positive','True Negative', 'F1','Matthews', 'AUC'  )
  # # table for stack models
  Results_Table_Stack = matrix(data = 0 , nrow = 13 , ncol = 4 ) #'glmStepAIC','stepQDA','xgbDART','PRIM', 'adaboost'
  colnames(Results_Table_Stack) = c('Stack-GLM','Stack-SVM','Stack-RF','Stack-XGBoost')#,'Stack-XGBoost','Stack-XGBoost.linear')
  rownames(Results_Table_Stack)=c('Accuracy' , 'Kappa', 'Sens', 'Spec','Precision' , 'Recall','True Positive',
                                  'False Negative','False Positive','True Negative', 'F1','Matthews','AUC')
  
  # ====== Train the models =======
  folds=caret::createFolds(Train_dataset$class, k = 10)
  index_in=list()
  index_out=list()
  for (i1 in seq_along(folds)){
    s=0
    for(i2 in c(1:10)){
      if(i2 != i1){
        temp_in=folds[[i2]]
        s=c(s,temp_in)
      }
    }
    index_in[i1]=list(as.integer(s))
    index_out[i1]= list(folds[[i1]] )
  }
  
  
  mytrainControl <- trainControl(method ="cv",  number = 10 , returnResamp = "final", #sampling='up',
                                 summaryFunction = twoClassSummary,savePredictions = "final",
                                 classProbs = TRUE, index = index_in,indexOut = index_out ) #,index = createResample(Train_dataset$class)
  
  print(paste0('dataset_',dataset_i))
  print('====== Training Base Models =====')
  algorithmList <- c( 'rf','xgbLinear','xgbTree','treebag','gbm') #'svmRadial',
  #algorithmList <- c( 'gbm')
  
  seed=10
  set.seed(seed)
  base_models <- caretList(class~., data=Train_dataset, trControl=mytrainControl, methodList=algorithmList)
  base_results <- resamples(base_models)
  print('====== Base models Results ====')
  print(summary(base_results))
  
  saveRDS(summary(base_results),paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/base_train_results_dataset_',dataset_i,'.rds'))
  
  
  Test_Classifier_Base_Train= function(x){
    Results=confusionMatrix(x$pred$pred,x$pred$obs, mode = 'prec_recall') #truth table
  }
  
  ROC_Test_Base_Train=function(x){
    probalities=cbind(x$pred$inhibiotrs,x$pred$noninhibiotrs)
    test_labels=x$pred$obs
    results=list(probalities,test_labels)
    return(results)
  }
  
  AUC_calc_base_Train=function(x){
    auc_result=auc(x$pred$obs,x$pred$inhibiotrs)
  }
  
  
  # ======== base classifiers Test ========
  Classifiers_base_train=list(
    Test_Classifier_Base_Train(base_models$rf),
    Test_Classifier_Base_Train(base_models$xgbLinear),
    Test_Classifier_Base_Train(base_models$xgbTree),
    Test_Classifier_Base_Train(base_models$treebag),
    Test_Classifier_Base_Train(base_models$gbm)
  )
  roc_test_base_train=list(
    ROC_Test_Base_Train(base_models$rf),
    ROC_Test_Base_Train(base_models$xgbLinear),
    ROC_Test_Base_Train(base_models$xgbTree),
    ROC_Test_Base_Train(base_models$treebag),
    ROC_Test_Base_Train(base_models$gbm)
  )
  
  AUC_base_train=list(
    AUC_calc_base_Train(base_models$rf),
    AUC_calc_base_Train(base_models$xgbLinear),
    AUC_calc_base_Train(base_models$xgbTree),
    AUC_calc_base_Train(base_models$treebag),
    AUC_calc_base_Train(base_models$gbm)
  )
  
  # Results table for base models train
  for (i in c(1:5) ){
    Results_Table_Base_train[1,i] = Classifiers_base_train[[i]]$overall[1]*100   # accuracy
    Results_Table_Base_train[2,i] = Classifiers_base_train[[i]]$overall[2]*100      # kappa
    Results_Table_Base_train[3,i] =  Classifiers_base_train[[i]]$byClass[5]*100  # precision
    Results_Table_Base_train[4,i] = Classifiers_base_train[[i]]$byClass[6]*100  # recall  
    Results_Table_Base_train[5,i] = Classifiers_base_train[[i]]$byClass[1]*100  # sens
    Results_Table_Base_train[6,i] = Classifiers_base_train[[i]]$byClass[2]*100   #spec
    Results_Table_Base_train[7,i] =Classifiers_base_train[[i]]$table[1,1] # TrPp
    Results_Table_Base_train[8,i] =Classifiers_base_train[[i]]$table[1,2] # FN
    Results_Table_Base_train[9,i] =Classifiers_base_train[[i]]$table[2,1] # FP
    Results_Table_Base_train[10,i] =Classifiers_base_train[[i]]$table[2,2] # TN
    Results_Table_Base_train[11,i] = Classifiers_base_train[[i]]$byClass[7]*100   #F1
    Results_Table_Base_train[12,i] = mcc(TP=Results_Table_Base_train[7,i], FP= Results_Table_Base_train[9,i], TN=Results_Table_Base_train[10,i], FN= Results_Table_Base_train[8,i]) # Matthews
    Results_Table_Base_train[13,i] = AUC_base_train[[i]]
  }
  
  print('Base results in training')
  print(Results_Table_Base_train)
  
  write.table(Results_Table_Base_train,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/base_train_results_dataset_',dataset_i,'.txt') )
  
  saveRDS(roc_test_base_train,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/base_train_predictions_dataset_',dataset_i,'.rds') )
  
  
  
  Test_Classifier_Base= function(x){
    predictions <- predict.train(x, Test_dataset) # predict.train
    Results=confusionMatrix(predictions, Test_dataset$class, mode = 'prec_recall') #truth table
  }
  
  ROC_Test_Base=function(x){
    probalities=predict.train(x, Test_dataset,type = "prob")
    test_labels=Test_dataset$class
    results=list(probalities,test_labels)
    return(results)
  }
  
  AUC_calc_base=function(x){
    predicted <- predict(x, Test_dataset, type="prob")[,'inhibiotrs']
    auc_result=auc( Test_dataset$class,predicted)
  }
  
  # ======== base classifiers Test ========
  Classifiers_base=list(
    Test_Classifier_Base(base_models$rf),
    Test_Classifier_Base(base_models$xgbLinear),
    Test_Classifier_Base(base_models$xgbTree),
    Test_Classifier_Base(base_models$treebag),
    Test_Classifier_Base(base_models$gbm)
  )
  roc_test_base=list(
    ROC_Test_Base(base_models$rf),
    ROC_Test_Base(base_models$xgbLinear),
    ROC_Test_Base(base_models$xgbTree),
    ROC_Test_Base(base_models$treebag),
    ROC_Test_Base(base_models$gbm)
  )
  
  AUC_base=list(
    AUC_calc_base(base_models$rf),
    AUC_calc_base(base_models$xgbLinear),
    AUC_calc_base(base_models$xgbTree),
    AUC_calc_base(base_models$treebag),
    AUC_calc_base(base_models$gbm)
  )
  
  # Results table for base models test
  for (i in c(1:5) ){
    Results_Table_Base[1,i] = Classifiers_base[[i]]$overall[1]*100   # accuracy
    Results_Table_Base[2,i] = Classifiers_base[[i]]$overall[2]*100      # kappa
    Results_Table_Base[3,i] =  Classifiers_base[[i]]$byClass[5]*100  # precision
    Results_Table_Base[4,i] = Classifiers_base[[i]]$byClass[6]*100  # recall  
    Results_Table_Base[5,i] = Classifiers_base[[i]]$byClass[1]*100  # sens
    Results_Table_Base[6,i] = Classifiers_base[[i]]$byClass[2]*100   #spec
    Results_Table_Base[7,i] =Classifiers_base[[i]]$table[1,1] # TrPp
    Results_Table_Base[8,i] =Classifiers_base[[i]]$table[1,2] # FN
    Results_Table_Base[9,i] =Classifiers_base[[i]]$table[2,1] # FP
    Results_Table_Base[10,i] =Classifiers_base[[i]]$table[2,2] # TN
    Results_Table_Base[11,i] = Classifiers_base[[i]]$byClass[7]*100   #F1
    Results_Table_Base[12,i] = mcc(TP=Results_Table_Base[7,i], FP= Results_Table_Base[9,i], TN=Results_Table_Base[10,i], FN= Results_Table_Base[8,i]) # Matthews
    Results_Table_Base[13,i] = AUC_base[[i]]
  }
  
  print('Base results in test')
  print(Results_Table_Base)
  
  write.table(Results_Table_Base,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/base_test_results_dataset_',dataset_i,'.txt') )
  saveRDS(roc_test_base,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/base_test_predictions_dataset_',dataset_i,'.rds'))
  
  
  print(paste0('dataset_',dataset_i))
  print('====== Training Stack Models =====')
  
  print('GLM-stack')
  set.seed(seed)
  stack.glm <- caretStack(base_models, method="glm", metric="Accuracy", trControl=mytrainControl)
  print(stack.glm)
  
  print('SVM-stack')
  set.seed(seed)
  stack.svm <- caretStack(base_models, method="svmRadial", metric="Accuracy", trControl=mytrainControl)
  print(stack.svm)
  
  print('RF-stack')
  set.seed(seed)
  stack.rf <- caretStack(base_models, method="rf", metric="Accuracy", trControl=mytrainControl)
  print(stack.rf)
  
  print('GBM-stack')
  set.seed(seed)
  stack.xgb <- caretStack(base_models, method="xgbTree", metric="Accuracy", trControl=mytrainControl)
  print(stack.xgb)
  
  print(paste0('dataset_',dataset_i))
  print('====== Stack models Results ====')
  stack_results<-resamples(list(STACK_GLM=stack.glm$ens_model,STACK_RF=stack.rf$ens_model,
                                STACK_XGBoost=stack.xgb$ens_model)
  )
  print(summary(stack_results))
  
  saveRDS(summary(stack_results),paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/stack_train_results_dataset_',dataset_i,'.rds')) 
  
  # ====== estimate the classifiers on the train dataset ======
  
  # Stack models train set prediction functions 
  Test_Classifier_Stack_train= function(x){
    Results=confusionMatrix(x$ens_model$pred$pred, x$ens_model$pred$obs, mode = 'prec_recall') #truth table
  }
  
  ROC_Test_Stack_train=function(x){
    probalities=cbind(x$ens_model$pred$inhibiotrs,x$ens_model$pred$noninhibiotrs)
    test_labels=x$ens_model$pred$obs
    results=list(probalities,test_labels)
    return(results)
  }
  
  AUC_calc_stack_train=function(x){
    auc_result=auc( x$ens_model$pred$obs,x$ens_model$pred$inhibiotrs)
  }
  # ================================
  
  
  
  # # ======== stack classifiers ========
  Classifiers_stack_train=list(
    Test_Classifier_Stack_train(stack.glm),
    Test_Classifier_Stack_train(stack.svm),
    Test_Classifier_Stack_train(stack.rf),
    Test_Classifier_Stack_train(stack.xgb)
    # Test_Classifier_Stack(stack.xgbLinear)
  )
  roc_test_stack_train=list(
    ROC_Test_Stack_train(stack.glm),
    ROC_Test_Stack_train(stack.svm),
    ROC_Test_Stack_train(stack.rf),
    ROC_Test_Stack_train(stack.xgb)
    # ROC_Test_Stack(stack.xgbLinear)
  )
  # =======================
  
  AUC_stack_train=list(
    AUC_calc_stack_train(stack.glm),
    AUC_calc_stack_train(stack.svm),
    AUC_calc_stack_train(stack.rf),
    AUC_calc_stack_train(stack.xgb)
  )
  
  #Final_ROC_results_prob_test_base[[i1]]=list(probabilities_mat_2_test_base)
  #Final_ROC_results_labels_test_base[[i1]]=list(testSet_labels_2_base)
  
  # # results table for stack models
  for (i in c(1:4) ){
    Results_Table_Stack_train[1,i] = Classifiers_stack_train[[i]]$overall[1]*100   # accurancy
    Results_Table_Stack_train[2,i] = Classifiers_stack_train[[i]]$overall[2]*100      # kappa
    Results_Table_Stack_train[3,i] =  Classifiers_stack_train[[i]]$byClass[5]*100  # precision
    Results_Table_Stack_train[4,i] = Classifiers_stack_train[[i]]$byClass[6]*100  # recall
    Results_Table_Stack_train[5,i] = Classifiers_stack_train[[i]]$byClass[1]*100  # sens
    Results_Table_Stack_train[6,i] = Classifiers_stack_train[[i]]$byClass[2]*100   #spec
    Results_Table_Stack_train[7,i] =Classifiers_stack_train[[i]]$table[1,1] # TrPp
    Results_Table_Stack_train[8,i] =Classifiers_stack_train[[i]]$table[1,2] # FN
    Results_Table_Stack_train[9,i] =Classifiers_stack_train[[i]]$table[2,1] # FP
    Results_Table_Stack_train[10,i] =Classifiers_stack_train[[i]]$table[2,2] # TN
    Results_Table_Stack_train[11,i] = Classifiers_stack_train[[i]]$byClass[7]*100   #F1
    Results_Table_Stack_train[12,i] = mcc(TP=Results_Table_Stack_train[7,i], FP= Results_Table_Stack_train[9,i], TN=Results_Table_Stack_train[10,i], FN= Results_Table_Stack_train[8,i]) # Matthews
    Results_Table_Stack_train[13,i] = AUC_stack_train[[i]]
  }
  # 
  # # # ROC - Test - stack
  # for (i in c(1:length(roc_test_stack))) {
  #   probabilities_mat_2_test_stack[i]=list(rbind(probabilities_mat_test_base,roc_test_stack[[i]][[1]]))
  #   testSet_labels_2_stack[i]=list( c(testSet_labels_stack,roc_test_stack[[i]][[2]]))
  # }
  
  print('Stack results in training')
  print(Results_Table_Stack_train)
  
  saveRDS(roc_test_stack_train,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/stack_train_predictions_dataset_',dataset_i,'.rds'))
  write.table(Results_Table_Stack_train,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/stack_train_results_dataset_',dataset_i,'.txt'))
  
  # ====== estimate the classifiers on the test dataset ======
  
  # Stack models test set prediction functions 
  Test_Classifier_Stack= function(x){
    predictions <- predict(x, Test_dataset)
    Results=confusionMatrix(predictions, Test_dataset$class, mode = 'prec_recall') #truth table
  }
  
  ROC_Test_Stack=function(x){
    probalities=predict(x, Test_dataset,type = "prob")
    test_labels=Test_dataset$class
    results=list(probalities,test_labels)
    return(results)
  }
  
  AUC_calc_stack=function(x){
    predicted <- predict(x, Test_dataset, type="prob")
    auc_result=auc( Test_dataset$class,predicted)
  }
  # ================================
  
  # # ======== stack classifiers ========
  Classifiers_stack=list(
    Test_Classifier_Stack(stack.glm),
    Test_Classifier_Stack(stack.svm),
    Test_Classifier_Stack(stack.rf),
    Test_Classifier_Stack(stack.xgb)
    # Test_Classifier_Stack(stack.xgbLinear)
  )
  roc_test_stack=list(
    ROC_Test_Stack(stack.glm),
    ROC_Test_Stack(stack.svm),
    ROC_Test_Stack(stack.rf),
    ROC_Test_Stack(stack.xgb)
    # ROC_Test_Stack(stack.xgbLinear)
  )
  # =======================
  
  AUC_stack=list(
    AUC_calc_stack(stack.glm),
    AUC_calc_stack(stack.svm),
    AUC_calc_stack(stack.rf),
    AUC_calc_stack(stack.xgb)
  )
  
  #Final_ROC_results_prob_test_base[[i1]]=list(probabilities_mat_2_test_base)
  #Final_ROC_results_labels_test_base[[i1]]=list(testSet_labels_2_base)
  
  # # results table for stack models
  for (i in c(1:4) ){
    Results_Table_Stack[1,i] = Classifiers_stack[[i]]$overall[1]*100   # accurancy
    Results_Table_Stack[2,i] = Classifiers_stack[[i]]$overall[2]*100      # kappa
    Results_Table_Stack[3,i] =  Classifiers_stack[[i]]$byClass[5]*100  # precision
    Results_Table_Stack[4,i] = Classifiers_stack[[i]]$byClass[6]*100  # recall
    Results_Table_Stack[5,i] = Classifiers_stack[[i]]$byClass[1]*100  # sens
    Results_Table_Stack[6,i] = Classifiers_stack[[i]]$byClass[2]*100   #spec
    Results_Table_Stack[7,i] =Classifiers_stack[[i]]$table[1,1] # TrPp
    Results_Table_Stack[8,i] =Classifiers_stack[[i]]$table[1,2] # FN
    Results_Table_Stack[9,i] =Classifiers_stack[[i]]$table[2,1] # FP
    Results_Table_Stack[10,i] =Classifiers_stack[[i]]$table[2,2] # TN
    Results_Table_Stack[11,i] = Classifiers_stack[[i]]$byClass[7]*100   #F1
    Results_Table_Stack[12,i] = mcc(TP=Results_Table_Stack[7,i], FP= Results_Table_Stack[9,i], TN=Results_Table_Stack[10,i], FN= Results_Table_Stack[8,i]) # Matthews
    Results_Table_Stack[13,i] = AUC_stack[[i]]
  }
  # 
  # # # ROC - Test - stack
  # for (i in c(1:length(roc_test_stack))) {
  #   probabilities_mat_2_test_stack[i]=list(rbind(probabilities_mat_test_base,roc_test_stack[[i]][[1]]))
  #   testSet_labels_2_stack[i]=list( c(testSet_labels_stack,roc_test_stack[[i]][[2]]))
  # }
  
  print('Stack results in Test')
  print(Results_Table_Stack)
  
  saveRDS(roc_test_stack,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/stack_test_predictions_dataset_',dataset_i,'.rds'))
  write.table(Results_Table_Stack,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/stack_test_results_dataset_',dataset_i,'.txt'))
  
  
} # close loop for datasets

