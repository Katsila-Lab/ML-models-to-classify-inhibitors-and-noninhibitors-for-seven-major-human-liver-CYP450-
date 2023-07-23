library(caret)
library(mltools)
library(caretEnsemble)
library(pROC)
library(gbm)

# ========= Prepare TRAINING data =========
print('Training data loading')
# ==================== Inhibitors ====================
# ----- interaction fingerprints -----
ifps_inh=readRDS('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP2A6_inh_train_small.rds')
# get the indexes of the molecules that have no interaction fingerprint - not calculated due to docking error
ifps_inh_na_idx=which(is.na(ifps_inh$X))
# remove the NA rows if any
if(length(ifps_inh_na_idx)==0){ifps_inh=ifps_inh}else{ifps_inh=ifps_inh[-ifps_inh_na_idx,]}
ifps_inh_ids=ifps_inh[,1]
ifps_inh=ifps_inh[,-c(1,2)]
# # ----- descriptors ------
# desc_inh=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2A6/New_data/inhibitors/inhibitors_descriptors.txt')
# # remove the molecules that do not have interaction fingerprints so as the tables have equal dimensions
# if(length(ifps_inh_na_idx)==0){desc_inh=desc_inh}else{desc_inh=desc_inh[-ifps_inh_na_idx,]}
# # ----- fp4 -----
# fp4_inh=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2A6/New_data/inhibitors/fingerprints/FP4.txt')
# if(length(ifps_inh_na_idx)==0){fp4_inh=fp4_inh}else{fp4_inh=fp4_inh[-ifps_inh_na_idx,]}
# # ----- maccs -----
# maccs_inh=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2A6/New_data/inhibitors/fingerprints/maccs.txt')
# if(length(ifps_inh_na_idx)==0){maccs_inh=maccs_inh}else{maccs_inh=maccs_inh[-ifps_inh_na_idx,]}
# # ----- estate -----
# estate_inh=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2A6/New_data/inhibitors/fingerprints/estate.txt')
# if(length(ifps_inh_na_idx)==0){estate_inh=estate_inh}else{estate_inh=estate_inh[-ifps_inh_na_idx,]}
# # ----- pubchem -----
# pubchem_inh=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2A6/New_data/inhibitors/fingerprints/pubchem.txt')
# if(length(ifps_inh_na_idx)==0){pubchem_inh=pubchem_inh}else{pubchem_inh=pubchem_inh[-ifps_inh_na_idx,]}
# # ----- extended -----
# extended_inh=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2A6/New_data/inhibitors/fingerprints/extended.txt')
# if(length(ifps_inh_na_idx)==0){extended_inh=extended_inh}else{extended_inh=extended_inh[-ifps_inh_na_idx,]}
# # ----- standard -----
# standard_inh=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2A6/New_data/inhibitors/fingerprints/standard.txt')
# if(length(ifps_inh_na_idx)==0){standard_inh=standard_inh}else{standard_inh=standard_inh[-ifps_inh_na_idx,]}
# # ----- graph -----
# graph_inh=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2A6/New_data/inhibitors/fingerprints/graph.txt')
# if(length(ifps_inh_na_idx)==0){graph_inh=graph_inh}else{graph_inh=graph_inh[-ifps_inh_na_idx,]}

# ==================== Noninhibitors ====================
# ----- inetraction fingerprints -----
ifps_non=readRDS('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP2A6_non_train_small.rds')
ifps_non=ifps_non[-c(361, 467, 493, 520, 522),] # remove those that could not generate 3d
# get the indexes of the molecules that have no interaction fingerprint - not calculated due to docking error
ifps_non_na_idx=which(is.na(ifps_non$X))
# remove the NA rows if any
if(length(ifps_non_na_idx)==0){ifps_non=ifps_non}else{ifps_non=ifps_non[-ifps_non_na_idx,]}
ifps_non_ids=ifps_non[,1]
ifps_non=ifps_non[,-c(1,2)]
# # ----- descriptors ------
# desc_non=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2A6/New_data/noninhibitors/noninhibitors_descriptors.txt')
# # remove the molecules that do not have interaction fingerprints so as the tables have equal dimensions
# if(length(ifps_non_na_idx)==0){desc_non=desc_non}else{desc_non=desc_non[-ifps_non_na_idx,]}
# # ----- fp4 -----
# fp4_non=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2A6/New_data/noninhibitors/fingerprints/FP4.txt')
# if(length(ifps_non_na_idx)==0){fp4_non=fp4_non}else{fp4_non=fp4_non[-ifps_non_na_idx,]}
# # ----- maccs -----
# maccs_non=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2A6/New_data/noninhibitors/fingerprints/maccs.txt')
# if(length(ifps_non_na_idx)==0){maccs_non=maccs_non}else{maccs_non=maccs_non[-ifps_non_na_idx,]}
# # ----- estate -----
# estate_non=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2A6/New_data/noninhibitors/fingerprints/estate.txt')
# if(length(ifps_non_na_idx)==0){estate_non=estate_non}else{estate_non=estate_non[-ifps_non_na_idx,]}
# # ----- pubchem -----
# pubchem_non=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2A6/New_data/noninhibitors/fingerprints/pubchem.txt')
# if(length(ifps_non_na_idx)==0){pubchem_non=pubchem_non}else{pubchem_non=pubchem_non[-ifps_non_na_idx,]}
# # ----- extended -----
# extended_non=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2A6/New_data/noninhibitors/fingerprints/extended.txt')
# if(length(ifps_non_na_idx)==0){extended_non=extended_non}else{extended_non=extended_non[-ifps_non_na_idx,]}
# # ----- standard -----
# standard_non=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2A6/New_data/noninhibitors/fingerprints/standard.txt')
# if(length(ifps_non_na_idx)==0){standard_non=standard_non}else{standard_non=standard_non[-ifps_non_na_idx,]}
# # ----- graph -----
# graph_non=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2A6/New_data/noninhibitors/fingerprints/graph.txt')
# if(length(ifps_non_na_idx)==0){graph_non=graph_non}else{graph_non=graph_non[-ifps_non_na_idx,]}


# ============= get the train index =======

# ------ inhibitors ------
# idx_train_inh=data.frame(desc_inh[sample(nrow(desc_inh)),])
# idx_train_inh=createDataPartition(idx_train_inh$topoShape, p=0.80, list=FALSE)
# idx_train_inh=as.vector(idx_train_inh)
# write.table(idx_train_inh,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2A6/Small/inhibitors_training_index.txt')
idx_train_inh=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2A6/Small/inhibitors_training_index.txt')
idx_train_inh=as.vector(idx_train_inh$x)

# ------ noninhibitors ------
# idx_train_non=data.frame(ifps_non[sample(nrow(ifps_non)),])
# idx_train_non=createDataPartition(idx_train_non$X0, p=0.80, list=FALSE)
# idx_train_non=as.vector(idx_train_non)
# write.table(idx_train_non,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2A6/Small/noninhibitors_training_index.txt')
idx_train_non=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2A6/Small/noninhibitors_training_index.txt')
idx_train_non=as.vector(idx_train_non$x)


# ============= SuperClasses =============
train_class=c(rep('inhibiotrs',length(idx_train_inh)),rep('noninhibiotrs',length(idx_train_non)) )
train_class=as.factor(train_class)

train_ids=c(ifps_inh_ids[idx_train_inh],ifps_non_ids[idx_train_non])

# 
# # ----- interaction fingerprints ------
# super_ipfs=rbind(ifps_inh[idx_train_inh,],ifps_non[idx_train_non,])
# colnames(super_ipfs)=paste0('inter_',colnames(super_ipfs))
# super_ipfs=super_ipfs[ , apply(super_ipfs, 2, function(x) !any(is.na(x)))]
# # ----- descriptors ------
# super_desc=rbind(desc_inh[idx_train_inh,],desc_non[idx_train_non,colnames(desc_inh)]) # 5756 x 316
# super_desc=do.call(data.frame,lapply(super_desc, function(x) replace(x, is.infinite(x),NA)))
# super_desc=super_desc[ , apply(super_desc, 2, function(x) !any(is.na(x)))]
# # ----- fp4 -----
# super_fp4=rbind(fp4_inh[idx_train_inh,],fp4_non[idx_train_non,])
# colnames(super_fp4)=paste0('fp4_',colnames(super_fp4))
# super_fp4=super_fp4[ , apply(super_fp4, 2, function(x) !any(is.na(x)))]
# # ----- maccs -----
# super_maccs=rbind(maccs_inh[idx_train_inh,],maccs_non[idx_train_non,])
# colnames(super_maccs)=paste0('maccs_',colnames(super_maccs))
# super_maccs=super_maccs[ , apply(super_maccs, 2, function(x) !any(is.na(x)))]
# # ----- estate -----
# super_estate=rbind(estate_inh[idx_train_inh,],estate_non[idx_train_non,])
# colnames(super_estate)=paste0('estate_',colnames(super_estate))
# super_estate=super_estate[ , apply(super_estate, 2, function(x) !any(is.na(x)))]
# # ----- pubchem -----
# super_pubchem=rbind(pubchem_inh[idx_train_inh,],pubchem_non[idx_train_non,])
# colnames(super_pubchem)=paste0('pubchem_',colnames(super_pubchem))
# super_pubchem=super_pubchem[ , apply(super_pubchem, 2, function(x) !any(is.na(x)))]
# # ----- extended -----
# super_extended=rbind(extended_inh[idx_train_inh,],extended_non[idx_train_non,])
# colnames(super_extended)=paste0('exte_',colnames(super_extended))
# super_extended=super_extended[ , apply(super_extended, 2, function(x) !any(is.na(x)))]
# # ----- standard -----
# super_standard=rbind(standard_inh[idx_train_inh,],standard_non[idx_train_non,])
# colnames(super_standard)=paste0('stand_',colnames(super_standard))
# super_standard=super_standard[ , apply(super_standard, 2, function(x) !any(is.na(x)))]
# # ----- graph -----
# super_graph=rbind(graph_inh[idx_train_inh,],graph_non[idx_train_non,])
# colnames(super_graph)=paste0('graph_',colnames(super_graph))
# super_graph=super_graph[ , apply(super_graph, 2, function(x) !any(is.na(x)))]
# 
# # -------- filter data  -----------
# # # remove features with low variance
# low_var=function(input_data){
#   #low_var=names(input_data[,-1])[nearZeroVar(input_data[,-1])]
#   low_var=names(input_data)[nearZeroVar(input_data)]
#   ix <- which(colnames(input_data) %in% low_var)
#   new_data=input_data[,-ix]
#   return(new_data)
# }
# 
# low_var_dat_1=low_var(super_ipfs)
# low_var_dat_2=low_var(super_desc)
# low_var_dat_3=low_var(super_fp4)
# low_var_dat_4=low_var(super_maccs)
# low_var_dat_5=low_var(super_estate)
# low_var_dat_6=low_var(super_pubchem)
# low_var_dat_7=low_var(super_extended)
# low_var_dat_8=low_var(super_standard)
# low_var_dat_9=low_var(super_graph)
# 
# # ------- select least correlated ------
# low_cor=function(input_data){
#   n=dim(input_data)[2]
#   #SSD_Class_Labels=data.frame(Class=input_data$Class)
#   correlationMatrix <- cor(input_data[,1:n]) # calculate correlation matrix
#   highlyCorrelated <- findCorrelation(correlationMatrix, cutoff=0.75) # find attributes that are highly corrected (ideally >0.75)
#   LOW_COR_feats= input_data[,-highlyCorrelated]
#   # LOW_COR_feats= cbind(label_data,input_data[,-highlyCorrelated])
#   # colnames(LOW_COR_feats)[1]='class'
#   return(LOW_COR_feats)
# }
# 
# low_cor_dat_1=low_cor(low_var_dat_1)
# low_cor_dat_2=low_cor(low_var_dat_2)
# low_cor_dat_3=low_cor(low_var_dat_3)
# low_cor_dat_4=low_cor(low_var_dat_4)
# low_cor_dat_5=low_cor(low_var_dat_5)
# low_cor_dat_6=low_cor(low_var_dat_6)
# low_cor_dat_7=low_cor(low_var_dat_7)
# low_cor_dat_8=low_cor(low_var_dat_8)
# low_cor_dat_9=low_cor(low_var_dat_9)
# 
# # RFE feature selection
# # Feature selection on each dataset alone
# ctrl <- rfeControl(functions = rfFuncs,
#                    method = "cv",
#                    number = 5,
#                    verbose = FALSE)
# 
# rfe_subsets = c(5,10,20:50,60,70,80,90,100,150,200,250,300,400,500,600)
# 
# # interactions fingerprints
# print('rfe ifps')
# ifps_rfe=rfe(low_cor_dat_1,train_class,
#              sizes = rfe_subsets,rfeControl = ctrl)
# ifps_rfe_res=(ifps_rfe[["results"]])
# ifps_rfe_opt=ifps_rfe[["optVariables"]]
# ifps_results_list=list(ifps_rfe_res,ifps_rfe_opt)
# 
# saveRDS(ifps_results_list,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2A6/Small/ifps_RFE_results_all_combinations.rds'))
# saveRDS(ifps_rfe,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2A6/Small/ifps_RFE.rds'))
# print(ifps_rfe_res)
# 
# # descriptors
# print('rfe desc')
# desc_rfe=rfe(low_cor_dat_2,train_class,
#              sizes = rfe_subsets,rfeControl = ctrl)
# desc_rfe_res=(desc_rfe[["results"]])
# desc_rfe_opt=desc_rfe[["optVariables"]]
# desc_results_list=list(desc_rfe_res,desc_rfe_opt)
# 
# saveRDS(desc_results_list,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2A6/Small/desc_RFE_results_all_combinations.rds'))
# saveRDS(desc_rfe,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2A6/Small/desc_RFE.rds'))
# print(desc_rfe_res)
# 
# # fingerprints fp4
# print('rfe fp4')
# fp4_rfe=rfe(low_cor_dat_3,train_class,
#             sizes = rfe_subsets,rfeControl = ctrl)
# fp4_rfe_res=(fp4_rfe[["results"]])
# fp4_rfe_opt=fp4_rfe[["optVariables"]]
# fp4_results_list=list(fp4_rfe_res,fp4_rfe_opt)
# 
# saveRDS(fp4_results_list,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2A6/Small/fp4_RFE_results_all_combinations.rds'))
# saveRDS(fp4_rfe,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2A6/Small/fp4_RFE.rds'))
# print(fp4_rfe_res)
# 
# # fingerprints maccs
# print('rfe maccs')
# maccs_rfe=rfe(low_cor_dat_4,train_class,
#               sizes = rfe_subsets,rfeControl = ctrl)
# maccs_rfe_res=maccs_rfe[["results"]]
# maccs_rfe_opt=maccs_rfe[["optVariables"]]
# maccs_results_list=list(maccs_rfe_res,maccs_rfe_opt)
# 
# saveRDS(maccs_results_list,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2A6/Small/maccs_RFE_results_all_combinations.rds'))
# saveRDS(maccs_rfe,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2A6/Small/maccs_RFE.rds'))
# print(maccs_rfe_res)
# 
# #fingerprints estate
# # print('rfe estate')
# # estate_rfe=rfe(low_cor_dat_5,train_class,
# #               sizes = rfe_subsets,rfeControl = ctrl)
# # estate_rfe_res=estate_rfe[["results"]]
# # estate_rfe_opt=estate_rfe[["optVariables"]]
# # estate_results_list=list(estate_rfe,estate_rfe_opt)
# # 
# # saveRDS(estate_results_list,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2A6/Small/estate_RFE_results_all_combinations.rds'))
# # saveRDS(estate_rfe,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2A6/Small/estate_RFE.rds'))
# # print(estate_rfe_res)
# 
# # fingerprints pubchem
# print('rfe pubchem')
# pubchem_rfe=rfe(low_cor_dat_6,train_class,
#                 sizes = rfe_subsets,rfeControl = ctrl)
# pubchem_rfe_res=pubchem_rfe[["results"]]
# pubchem_rfe_opt=pubchem_rfe[["optVariables"]]
# pubchem_results_list=list(pubchem_rfe_res,pubchem_rfe_opt)
# 
# saveRDS(pubchem_results_list,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2A6/Small/pubchem_RFE_results_all_combinations.rds'))
# saveRDS(pubchem_rfe,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2A6/Small/pubchem_RFE.rds'))
# print(pubchem_rfe_res)
# 
# # fingerprints extended
# print('rfe extended')
# extended_rfe=rfe(low_cor_dat_7,train_class,
#                  sizes = rfe_subsets,rfeControl = ctrl)
# extended_rfe_res=extended_rfe[["results"]]
# extended_rfe_opt=extended_rfe[["optVariables"]]
# extended_results_list=list(extended_rfe_res,extended_rfe_opt)
# 
# saveRDS(extended_results_list,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2A6/Small/extended_RFE_results_all_combinations.rds'))
# saveRDS(extended_rfe,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2A6/Small/extended_RFE.rds'))
# print(extended_rfe_res)
# 
# # fingerprints standard
# print('rfe standard')
# standard_rfe=rfe(low_cor_dat_8,train_class,
#                  sizes = rfe_subsets,rfeControl = ctrl)
# standard_rfe_res=(standard_rfe[["results"]])
# standard_rfe_opt=standard_rfe[["optVariables"]]
# standard_results_list=list(standard_rfe_res,standard_rfe_opt)
# 
# saveRDS(standard_results_list,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2A6/Small/standard_RFE_results_all_combinations.rds'))
# saveRDS(standard_rfe,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2A6/Small/standard_RFE.rds'))
# print(standard_rfe_res)
# 
# # fingerprints graph
# print('rfe graph')
# graph_rfe=rfe(low_cor_dat_9,train_class,
#               sizes = rfe_subsets,rfeControl = ctrl)
# graph_rfe_res=graph_rfe[["results"]]
# graph_rfe_opt=graph_rfe[["optVariables"]]
# graph_results_list=list(graph_rfe_res,graph_rfe_opt)
# 
# saveRDS(graph_results_list,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2A6/Small/graph_RFE_results_all_combinations.rds'))
# saveRDS(graph_rfe,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2A6/Small/graph_RFE.rds'))
# print(graph_rfe_res)
# 
# # -------- each feature type alone ----------
# 
# # ----- interaction fingerprints ------
# dataset_1=low_cor_dat_1[,ifps_rfe_opt]
# # ----- descriptors ------
# dataset_2=low_cor_dat_2[,desc_rfe_opt]
# # ----- fp4 -----
# dataset_3=low_cor_dat_3[,fp4_rfe_opt]
# # ----- maccs -----
# dataset_4=low_cor_dat_4[,maccs_rfe_opt]
# # ----- estate ----- # 
# #dataset_5=low_cor_dat_5[,estate_rfe_opt]
# # ----- pubchem -----
# dataset_6=low_cor_dat_6[,pubchem_rfe_opt]
# # ----- extended -----
# dataset_7=low_cor_dat_7[,extended_rfe_opt]
# # ----- standard -----
# dataset_8=low_cor_dat_8[,standard_rfe_opt]
# # ----- graph -----
# dataset_9=low_cor_dat_9[,graph_rfe_opt]
# 
# # # ------- mixed  descriptors & fingeprints --------
# # ----- desciptors-fp4 -----
# dataset_10=cbind(dataset_2,dataset_3)
# # ----- desciptors-maccs -----
# dataset_11=cbind(dataset_2,dataset_4)
# # ----- desciptors-estate -----
# #dataset_12=cbind(dataset_2,dataset_5) # 
# # ----- desciptors-pubchem -----
# dataset_13=cbind(dataset_2,dataset_6)
# # # ----- desciptors-extended ------
# dataset_14=cbind(dataset_2,dataset_7)
# # ----- desciptors-standard -----
# dataset_15=cbind(dataset_2,dataset_8)
# # ----- desciptors-graph -----
# dataset_16=cbind(dataset_2,dataset_9)
# 
# # # ------- mixed interaction fingeprints, descriptors & fingeprints --------
# # ----- interaction-desciptors-fp4 -----
# dataset_17=cbind(dataset_1,dataset_2,dataset_3)
# # ----- interaction-desciptors-maccs -----
# dataset_18=cbind(dataset_1,dataset_2,dataset_4)
# # ----- interaction-desciptors-estate -----
# #dataset_19=cbind(dataset_1,dataset_2,dataset_5) # 
# # ----- interacrion-desciptors-pubchem -----
# dataset_20=cbind(dataset_1,dataset_2,dataset_6)
# # # ----- interaction-desciptors-extended ------
# dataset_21=cbind(dataset_1,dataset_2,dataset_7)
# # ----- interaction-desciptors-standard -----
# dataset_22=cbind(dataset_1,dataset_2,dataset_8)
# # ----- interaction-desciptors-graph -----
# dataset_23=cbind(dataset_1,dataset_2,dataset_9)
# 
# 
# train_datasets=list(dataset_1,dataset_2,dataset_3,dataset_4,#dataset_5,
#                     dataset_6,dataset_7,dataset_8,dataset_9,dataset_10,
#                     dataset_11,#dataset_12,
#                     dataset_13,dataset_14,dataset_15,dataset_16,
#                     dataset_17,dataset_18,#dataset_19,
#                     dataset_20,dataset_21,dataset_22,dataset_23)
# 
# train_features=list(colnames(dataset_1),colnames(dataset_2),colnames(dataset_3),colnames(dataset_4),#colnames(dataset_5),
#                     colnames(dataset_6),colnames(dataset_7),colnames(dataset_8),colnames(dataset_9),colnames(dataset_10),
#                     colnames(dataset_11),#colnames(dataset_12),
#                     colnames(dataset_13),colnames(dataset_14),colnames(dataset_15),
#                     colnames(dataset_16),colnames(dataset_17),colnames(dataset_18),#colnames(dataset_19),
#                     colnames(dataset_20),
#                     colnames(dataset_21),colnames(dataset_22),colnames(dataset_23)
# )

# saveRDS(train_datasets,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2A6/Small/train_datasets.rds')
# saveRDS(train_features,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2A6/Small/train_features.rds')

train_datasets=readRDS('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2A6/Small/train_datasets.rds')
train_features=readRDS('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2A6/Small/train_features.rds')

# # ========= Prepare VALIDATION data =========
# print('Validation data loading')
# # ==================== Inhibitors ====================
# # ----- interaction fingerprints ------
ifps_inh_test=ifps_inh[-idx_train_inh,]
# # ----- descriptors ------
# desc_inh_test=desc_inh[-idx_train_inh,]
# # ----- fp4 ----- 
# fp4_inh_test=fp4_inh[-idx_train_inh,]
# # ----- maccs -----
# maccs_inh_test=maccs_inh[-idx_train_inh,]
# # ----- estate -----
# estate_inh_test=estate_inh[-idx_train_inh,]
# # ----- pubchem -----
# pubchem_inh_test=pubchem_inh[-idx_train_inh,]
# # ----- extended -----
# extended_inh_test=extended_inh[-idx_train_inh,]
# # ----- standard -----
# standard_inh_test=standard_inh[-idx_train_inh,]
# # ----- graph -----
# graph_inh_test=graph_inh[-idx_train_inh,]
# 
# # ==================== Noninhibitors ====================
# # ----- interaction fingerprints ------
ifps_non_test=ifps_non[-idx_train_non,]
# # ----- descriptors ------
# desc_non_test= desc_non[-idx_train_non,]
# # ----- fp4 ----- 
# fp4_non_test= fp4_non[-idx_train_non,]
# # ----- maccs -----
# maccs_non_test= maccs_non[-idx_train_non,]
# # ----- estate -----
# estate_non_test= estate_non[-idx_train_non,]
# # ----- pubchem -----
# pubchem_non_test= pubchem_non[-idx_train_non,]
# # ----- extended -----
# extended_non_test= extended_non[-idx_train_non,]
# # ----- standard -----
# standard_non_test= standard_non[-idx_train_non,]
# # ----- graph -----
# graph_non_test= graph_non[-idx_train_non,]
# 
# # ============= SuperClasses =============
class_test=c(rep('inhibiotrs',dim(ifps_inh_test)[1]),rep('noninhibiotrs',dim(ifps_non_test)[1]) )
class_test=as.factor(class_test)

test_ids=c(ifps_inh_ids[-idx_train_inh],ifps_non_ids[-idx_train_non])

# 
# # ----- interaction fongureprints ------
# super_ifps_test=rbind(ifps_inh_test,ifps_non_test[,colnames(ifps_inh_test)]) 
# colnames(super_ifps_test)=paste0('inter_',colnames(super_ifps_test))
# dataset_1_test=super_ifps_test[,train_features[[1]] ]
# # ----- descriptors ------
# super_desc_test=rbind(desc_inh_test,desc_non_test[,colnames(desc_inh_test)]) 
# #super_desc_test=cbind(class_test,super_desc_test)
# super_desc_test=do.call(data.frame,lapply(super_desc_test, function(x) replace(x, is.infinite(x),NA)))
# dataset_2_test=super_desc_test[,train_features[[2]] ]
# # ----- fp4 ----- 
# super_fp4_test=rbind(fp4_inh_test,fp4_non_test)
# colnames(super_fp4_test)=paste0('fp4_',colnames(super_fp4_test))
# dataset_3_test=super_fp4_test[,train_features[[3]]]
# # ----- maccs -----
# super_maccs_test=rbind(maccs_inh_test,maccs_non_test)
# colnames(super_maccs_test)=paste0('maccs_',colnames(super_maccs_test))
# dataset_4_test=super_maccs_test[,train_features[[4]]]
# # ----- estate -----
# # super_estate_test=rbind(estate_inh_test,estate_non_test)
# # colnames(super_estate_test)=paste0('estate_',colnames(super_estate_test))
# # dataset_5_test=super_estate_test[,train_features[[5]]]
# # ----- pubchem -----
# super_pubchem_test=rbind(pubchem_inh_test,pubchem_non_test)
# colnames(super_pubchem_test)=paste0('pubchem_',colnames(super_pubchem_test))
# dataset_6_test=super_pubchem_test[,train_features[[5]]]
# # ----- extended -----
# super_extended_test=rbind(extended_inh_test,extended_non_test)
# colnames(super_extended_test)=paste0('exte_',colnames(super_extended_test))
# dataset_7_test=super_extended_test[,train_features[[6]]]
# # ----- standard -----
# super_standard_test=rbind(standard_inh_test,standard_non_test)
# colnames(super_standard_test)=paste0('stand_',colnames(super_standard_test))
# dataset_8_test=super_standard_test[,train_features[[7]]]
# # ----- graph -----
# super_graph_test=rbind(graph_inh_test,graph_non_test)
# colnames(super_graph_test)=paste0('graph_',colnames(super_graph_test))
# dataset_9_test=super_graph_test[,train_features[[8]]]
# 
# # ------------- Descriptors - Fingerprints -----------
# # ----- desciptors-fp4 ----- 
# desc_fp4_test=cbind(super_desc_test,super_fp4_test)
# dataset_10_test=desc_fp4_test[ ,train_features[[9]]]
# # ----- desciptors-maccs -----
# desc_maccs_test=cbind(super_desc_test,super_maccs_test)
# dataset_11_test=desc_maccs_test[ ,train_features[[10]]]
# # ----- desciptors-estate -----
# # desc_estate_test=cbind(super_desc_test,super_estate_test)
# # dataset_12_test=desc_estate_test[ , train_features[[11]]]
# # ----- desciptors-pubchem -----
# desc_pubchem_test=cbind(super_desc_test,super_pubchem_test)
# dataset_13_test=desc_pubchem_test[ , train_features[[11]]]
# # # ----- desciptors-extended ------
# desc_extended_test=cbind(super_desc_test,super_extended_test)
# dataset_14_test=desc_extended_test[ ,train_features[[12]]]
# # ----- desciptors-standard -----
# desc_standard_test=cbind(super_desc_test,super_standard_test)
# dataset_15_test=desc_standard_test[ ,train_features[[13]]]
# # ----- desciptors-graph -----
# desc_graph_test=cbind(super_desc_test,super_graph_test)
# dataset_16_test=desc_graph_test[ , train_features[[14]]]
# 
# 
# # # ------- mixed descriptors & fingeprints & interaction fingerprints--------
# # ----- desciptors-fp4 ----- 
# int_desc_fp4_test=cbind(super_desc_test,super_fp4_test, super_ifps_test)
# dataset_17_test=int_desc_fp4_test[ ,train_features[[15]]]
# # ----- desciptors-maccs -----
# int_desc_maccs_test=cbind(super_desc_test,super_maccs_test,super_ifps_test)
# dataset_18_test=int_desc_maccs_test[ ,train_features[[16]]]
# # ----- desciptors-estate -----
# # int_desc_estate_test=cbind(super_desc_test,super_estate_test,super_ifps_test)
# # dataset_19_test=int_desc_estate_test[ , train_features[[17]]]
# # ----- desciptors-pubchem -----
# int_desc_pubchem_test=cbind(super_desc_test,super_pubchem_test,super_ifps_test)
# dataset_20_test=int_desc_pubchem_test[ , train_features[[17]]]
# # # ----- desciptors-extended ------
# int_desc_extended_test=cbind(super_desc_test,super_extended_test,super_ifps_test)
# dataset_21_test=int_desc_extended_test[ ,train_features[[18]]]
# # ----- desciptors-standard -----
# int_desc_standard_test=cbind(super_desc_test,super_standard_test,super_ifps_test)
# dataset_22_test=int_desc_standard_test[ ,train_features[[19]]]
# # ----- desciptors-graph -----
# int_desc_graph_test=cbind(super_desc_test,super_graph_test,super_ifps_test)
# dataset_23_test=int_desc_graph_test[ , train_features[[20]]]
# 
# 
# 
# test_datasets=list(dataset_1_test,dataset_2_test,dataset_3_test,dataset_4_test,#dataset_5_test,
#                    dataset_6_test,dataset_7_test,dataset_8_test,dataset_9_test,dataset_10_test,
#                    dataset_11_test,#dataset_12_test,
#                    dataset_13_test,dataset_14_test,dataset_15_test,dataset_16_test,
#                    dataset_17_test,dataset_18_test,#dataset_19_test,
#                    dataset_20_test,dataset_21_test,dataset_22_test,dataset_23_test
#                    
# )

# saveRDS(test_datasets,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2A6/Small/test_datasets_.rds')

test_datasets=readRDS('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2A6/Small/test_datasets_.rds')

print('data preparation has finished')

for (dataset_i in c(1:length(train_datasets) )) { # :length(train_datasets) 
  
  train_dataset=cbind(train_class,train_datasets[[dataset_i]])
  test_dataset=cbind(class_test,test_datasets[[dataset_i]])
  colnames(test_dataset)[1]='class'
  
  print(paste0('preprocessing_dataset_',dataset_i))
  preprocessParams = preProcess(train_dataset[,-1], method=c("range"))
  
  # transform the dataset using the parameters
  Train_transformed = predict(preprocessParams,train_dataset[,-1])
  Train_transformed = cbind(class=train_dataset[,1],Train_transformed)
  Train_dataset=Train_transformed
  # shuffle data
  rownames(Train_dataset)=train_ids
  Train_dataset= data.frame(Train_dataset[sample(nrow(Train_dataset)),])
  
  saveRDS(Train_dataset,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2A6/Small/Train_data/Train_dataset_',dataset_i,'.rds'))
  
  Test_transformed = predict(preprocessParams, test_dataset[,-1])
  Test_transformed = cbind(class=test_dataset[,1],Test_transformed)
  Test_dataset =Test_transformed
  Test_dataset=na.omit(Test_dataset)
  
  rownames(Test_dataset)=test_ids
  saveRDS(Test_dataset,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2A6/Small/Test_data/Test_dataset_',dataset_i,'.rds'))
  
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
  # # # table for stack models
  # Results_Table_Stack_train = matrix(data = 0 , nrow = 13 , ncol = 4 ) #'glmStepAIC','stepQDA','xgbDART','PRIM', 'adaboost'
  # colnames(Results_Table_Stack_train) = c('Stack-GLM','Stack-SVM','Stack-RF','Stack-XGBoost')#,'Stack-XGBoost','Stack-XGBoost.linear')
  # rownames(Results_Table_Stack_train)=c('Accuracy' , 'Kappa', 'Sens', 'Spec','Precision' , 'Recall','True Positive',
  #                                       'False Negative','False Positive','True Negative', 'F1','Matthews','AUC')
  # 
  # ----- Create Table for Test Results ------
  # table for base models
  
  Results_Table_Base = matrix(data = 0 , nrow = 13 , ncol = 5 ) #'glmStepAIC','stepQDA','xgbDART','PRIM', 'adaboost','deepboost','xgbDART' 'SVM',
  colnames(Results_Table_Base) = c('RF','xgbLinear','xgbTree',
                                   'treebag','gbm') 
  rownames(Results_Table_Base)=c('Accuracy' , 'Kappa', 'Sens', 'Spec','Precision' , 'Recall','True Positive',
                                 'False Negative','False Positive','True Negative', 'F1','Matthews', 'AUC'  )
  # # # table for stack models
  # Results_Table_Stack = matrix(data = 0 , nrow = 13 , ncol = 4 ) #'glmStepAIC','stepQDA','xgbDART','PRIM', 'adaboost'
  # colnames(Results_Table_Stack) = c('Stack-GLM','Stack-SVM','Stack-RF','Stack-XGBoost')#,'Stack-XGBoost','Stack-XGBoost.linear')
  # rownames(Results_Table_Stack)=c('Accuracy' , 'Kappa', 'Sens', 'Spec','Precision' , 'Recall','True Positive',
  #                                 'False Negative','False Positive','True Negative', 'F1','Matthews','AUC')
  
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
  
  saveRDS(summary(base_results),paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2A6/Small/base_train_results_dataset_',dataset_i,'.rds'))
  
  Test_Classifier_Base_Train= function(x){
    #my_train=cbind(x$pred$pred,x$pred$obs) Train_dataset
    Results=confusionMatrix(x$pred$pred,x$pred$obs, mode = 'prec_recall')
    #Results=confusionMatrix(x$pred$pred,x$pred$obs, mode = 'prec_recall') #truth table , y:,x$pred$obs Train_dataset$class
  }

  ROC_Test_Base_Train=function(x){
    probalities=cbind(x$pred$inhibiotrs,x$pred$noninhibiotrs)
    test_labels=x$pred$obs #Train_dataset$class #x$pred$obs
    results=list(probalities,test_labels)
    return(results)
  }

  AUC_calc_base_Train=function(x){
    auc_result=auc(x$pred$obs,x$pred$inhibiotrs) #x=x$pred$obs Train_dataset$class
  }

  ROC_Base_Train=function(x){
    my_probs=cbind(x$pred$inhibiotrs,x$pred$noninhibiotrs,x$pred$obs)
    my_probs=as.data.frame(my_probs)
    colnames(my_probs)=c('Pred_Inhibitors','Pred_Noninhibitors','Observed')
    return(my_probs)
  }
  
  # Train_Classifier_Base= function(x){
  #   predictions <- predict.train(x, Train_dataset) # predict.train
  #   Results=confusionMatrix(predictions, Train_dataset$class, mode = 'prec_recall') #truth table
  # }
  # 
  # ROC_Train_Base=function(x){
  #   probalities=predict.train(x, Train_dataset,type = "prob")
  #   test_labels=Train_dataset$class
  #   results=list(probalities,test_labels)
  #   return(results)
  # }
  # 
  # AUC_Train_calc_base=function(x){
  #   predicted <- predict(x, Train_dataset, type="prob")[,'inhibiotrs']
  #   auc_result=auc( Train_dataset$class,predicted)
  # }
  # 
  
  # ======== base classifiers Test ========
  Classifiers_base_train=list(
    Test_Classifier_Base_Train(base_models$rf),
    Test_Classifier_Base_Train(base_models$xgbLinear),
    Test_Classifier_Base_Train(base_models$xgbTree),
    Test_Classifier_Base_Train(base_models$treebag),
    Test_Classifier_Base_Train(base_models$gbm)
  )
  
  # # ----------- test hypothesis -----------
  # Classifiers_base_train2=list(
  #   Test_Classifier_Base_Train(base_models$rf),
  #   Test_Classifier_Base_Train(base_models$xgbLinear),
  #   Test_Classifier_Base_Train(base_models$xgbTree),
  #   Test_Classifier_Base_Train(base_models$treebag),
  #   Test_Classifier_Base_Train(base_models$gbm)
  # )
  # # ---------------------------------------
  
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
  
 preds_train=list(
   ROC_Base_Train(base_models$rf),
   ROC_Base_Train(base_models$xgbLinear),
   ROC_Base_Train(base_models$xgbTree),
   ROC_Base_Train(base_models$treebag),
   ROC_Base_Train(base_models$gbm)
  )
  
  # # ----------- test hypothesis -----------
  # AUC_base_train2=list(
  #   AUC_calc_base_Train(base_models$rf),
  #   AUC_calc_base_Train(base_models$xgbLinear),
  #   AUC_calc_base_Train(base_models$xgbTree),
  #   AUC_calc_base_Train(base_models$treebag),
  #   AUC_calc_base_Train(base_models$gbm)
  # )
  # # ---------------------------------------
  
  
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
  
  write.table(Results_Table_Base_train,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2A6/Small/base_train_results_dataset_',dataset_i,'.txt') )
  saveRDS(roc_test_base_train,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2A6/Small/base_train_predictions_dataset_',dataset_i,'.rds') )
  saveRDS(preds_train,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2A6/Small/train_preds_dataset_',dataset_i,'.rds') )
  
  
  # # Hypotheisis testing matrix
  # Results_Table_Base_train2 = matrix(data = 0 , nrow = 13 , ncol = 5 ) #'glmStepAIC','stepQDA','xgbDART','PRIM', 'adaboost','deepboost','xgbDART' 'SVM',
  # colnames(Results_Table_Base_train2) = c('RF','xgbLinear','xgbTree',
  #                                        'treebag','gbm') 
  # rownames(Results_Table_Base_train2)=c('Accuracy' , 'Kappa', 'Sens', 'Spec','Precision' , 'Recall','True Positive',
  #                                      'False Negative','False Positive','True Negative', 'F1','Matthews', 'AUC'  )
  # 
  # for (i in c(1:5) ){
  #   Results_Table_Base_train2[1,i] = Classifiers_base_train2[[i]]$overall[1]*100   # accuracy
  #   Results_Table_Base_train2[2,i] = Classifiers_base_train2[[i]]$overall[2]*100      # kappa
  #   Results_Table_Base_train2[3,i] =  Classifiers_base_train2[[i]]$byClass[5]*100  # precision
  #   Results_Table_Base_train2[4,i] = Classifiers_base_train2[[i]]$byClass[6]*100  # recall  
  #   Results_Table_Base_train2[5,i] = Classifiers_base_train2[[i]]$byClass[1]*100  # sens
  #   Results_Table_Base_train2[6,i] = Classifiers_base_train2[[i]]$byClass[2]*100   #spec
  #   Results_Table_Base_train2[7,i] =Classifiers_base_train2[[i]]$table[1,1] # TrPp
  #   Results_Table_Base_train2[8,i] =Classifiers_base_train2[[i]]$table[1,2] # FN
  #   Results_Table_Base_train2[9,i] =Classifiers_base_train2[[i]]$table[2,1] # FP
  #   Results_Table_Base_train2[10,i] =Classifiers_base_train2[[i]]$table[2,2] # TN
  #   Results_Table_Base_train2[11,i] = Classifiers_base_train2[[i]]$byClass[7]*100   #F1
  #   Results_Table_Base_train2[12,i] = mcc(TP=Results_Table_Base_train2[7,i], FP= Results_Table_Base_train2[9,i], TN=Results_Table_Base_train2[10,i], FN= Results_Table_Base_train2[8,i]) # Matthews
  #   Results_Table_Base_train2[13,i] = AUC_base_train2[[i]]
  # }
  # 
  # write.table(Results_Table_Base_train2,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2A6/Small/train_results_dataset_',dataset_i,'.txt') )
  # 
  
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
  
  VarImportance=function(x){
    predictors_importance=varImp(x,scale=TRUE)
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
  
  Classifiers_Importance=list(
    VarImportance(base_models$rf),
    VarImportance(base_models$xgbLinear),
    VarImportance(base_models$xgbTree),
    VarImportance(base_models$treebag),
    VarImportance(base_models$gbm)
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
  
  write.table(Results_Table_Base,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2A6/Small/base_test_results_dataset_',dataset_i,'.txt') )
  saveRDS(roc_test_base,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2A6/Small/base_test_predictions_dataset_',dataset_i,'.rds'))
  saveRDS(Classifiers_Importance,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2A6/Small/base_preictors_importance_dataset_',dataset_i,'.rds'))
  
  
  # print(paste0('dataset_',dataset_i))
  # print('====== Training Stack Models =====')
  # 
  # print('GLM-stack')
  # set.seed(seed)
  # stack.glm <- caretStack(base_models, method="glm", metric="Accuracy", trControl=mytrainControl)
  # print(stack.glm)
  # 
  # print('SVM-stack')
  # set.seed(seed)
  # stack.svm <- caretStack(base_models, method="svmRadial", metric="Accuracy", trControl=mytrainControl)
  # print(stack.svm)
  # 
  # print('RF-stack')
  # set.seed(seed)
  # stack.rf <- caretStack(base_models, method="rf", metric="Accuracy", trControl=mytrainControl)
  # print(stack.rf)
  # 
  # print('GBM-stack')
  # set.seed(seed)
  # stack.xgb <- caretStack(base_models, method="xgbTree", metric="Accuracy", trControl=mytrainControl)
  # print(stack.xgb)
  # 
  # print(paste0('dataset_',dataset_i))
  # print('====== Stack models Results ====')
  # stack_results<-resamples(list(STACK_GLM=stack.glm$ens_model,STACK_RF=stack.rf$ens_model,
  #                               STACK_XGBoost=stack.xgb$ens_model)
  # )
  # print(summary(stack_results))
  # 
  # saveRDS(summary(stack_results),paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/stack_train_results_dataset_',dataset_i,'.rds')) 
  # 
  # # ====== estimate the classifiers on the train dataset ======
  # 
  # # Stack models train set prediction functions 
  # Test_Classifier_Stack_train= function(x){
  #   Results=confusionMatrix(x$ens_model$pred$pred, x$ens_model$pred$obs, mode = 'prec_recall') #truth table
  # }
  # 
  # ROC_Test_Stack_train=function(x){
  #   probalities=cbind(x$ens_model$pred$inhibiotrs,x$ens_model$pred$noninhibiotrs)
  #   test_labels=x$ens_model$pred$obs
  #   results=list(probalities,test_labels)
  #   return(results)
  # }
  # 
  # AUC_calc_stack_train=function(x){
  #   auc_result=auc( x$ens_model$pred$obs,x$ens_model$pred$inhibiotrs)
  # }
  # # ================================
  # 
  # 
  # 
  # # # ======== stack classifiers ========
  # Classifiers_stack_train=list(
  #   Test_Classifier_Stack_train(stack.glm),
  #   Test_Classifier_Stack_train(stack.svm),
  #   Test_Classifier_Stack_train(stack.rf),
  #   Test_Classifier_Stack_train(stack.xgb)
  #   # Test_Classifier_Stack(stack.xgbLinear)
  # )
  # roc_test_stack_train=list(
  #   ROC_Test_Stack_train(stack.glm),
  #   ROC_Test_Stack_train(stack.svm),
  #   ROC_Test_Stack_train(stack.rf),
  #   ROC_Test_Stack_train(stack.xgb)
  #   # ROC_Test_Stack(stack.xgbLinear)
  # )
  # # =======================
  # 
  # AUC_stack_train=list(
  #   AUC_calc_stack_train(stack.glm),
  #   AUC_calc_stack_train(stack.svm),
  #   AUC_calc_stack_train(stack.rf),
  #   AUC_calc_stack_train(stack.xgb)
  # )
  # 
  # #Final_ROC_results_prob_test_base[[i1]]=list(probabilities_mat_2_test_base)
  # #Final_ROC_results_labels_test_base[[i1]]=list(testSet_labels_2_base)
  # 
  # # # results table for stack models
  # for (i in c(1:4) ){
  #   Results_Table_Stack_train[1,i] = Classifiers_stack_train[[i]]$overall[1]*100   # accurancy
  #   Results_Table_Stack_train[2,i] = Classifiers_stack_train[[i]]$overall[2]*100      # kappa
  #   Results_Table_Stack_train[3,i] =  Classifiers_stack_train[[i]]$byClass[5]*100  # precision
  #   Results_Table_Stack_train[4,i] = Classifiers_stack_train[[i]]$byClass[6]*100  # recall
  #   Results_Table_Stack_train[5,i] = Classifiers_stack_train[[i]]$byClass[1]*100  # sens
  #   Results_Table_Stack_train[6,i] = Classifiers_stack_train[[i]]$byClass[2]*100   #spec
  #   Results_Table_Stack_train[7,i] =Classifiers_stack_train[[i]]$table[1,1] # TrPp
  #   Results_Table_Stack_train[8,i] =Classifiers_stack_train[[i]]$table[1,2] # FN
  #   Results_Table_Stack_train[9,i] =Classifiers_stack_train[[i]]$table[2,1] # FP
  #   Results_Table_Stack_train[10,i] =Classifiers_stack_train[[i]]$table[2,2] # TN
  #   Results_Table_Stack_train[11,i] = Classifiers_stack_train[[i]]$byClass[7]*100   #F1
  #   Results_Table_Stack_train[12,i] = mcc(TP=Results_Table_Stack_train[7,i], FP= Results_Table_Stack_train[9,i], TN=Results_Table_Stack_train[10,i], FN= Results_Table_Stack_train[8,i]) # Matthews
  #   Results_Table_Stack_train[13,i] = AUC_stack_train[[i]]
  # }
  # # 
  # # # # ROC - Test - stack
  # # for (i in c(1:length(roc_test_stack))) {
  # #   probabilities_mat_2_test_stack[i]=list(rbind(probabilities_mat_test_base,roc_test_stack[[i]][[1]]))
  # #   testSet_labels_2_stack[i]=list( c(testSet_labels_stack,roc_test_stack[[i]][[2]]))
  # # }
  # 
  # print('Stack results in training')
  # print(Results_Table_Stack_train)
  # 
  # saveRDS(roc_test_stack_train,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/stack_train_predictions_dataset_',dataset_i,'.rds'))
  # write.table(Results_Table_Stack_train,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/stack_train_results_dataset_',dataset_i,'.txt'))
  # 
  # # ====== estimate the classifiers on the test dataset ======
  # 
  # # Stack models test set prediction functions 
  # Test_Classifier_Stack= function(x){
  #   predictions <- predict(x, Test_dataset)
  #   Results=confusionMatrix(predictions, Test_dataset$class, mode = 'prec_recall') #truth table
  # }
  # 
  # ROC_Test_Stack=function(x){
  #   probalities=predict(x, Test_dataset,type = "prob")
  #   test_labels=Test_dataset$class
  #   results=list(probalities,test_labels)
  #   return(results)
  # }
  # 
  # AUC_calc_stack=function(x){
  #   predicted <- predict(x, Test_dataset, type="prob")
  #   auc_result=auc( Test_dataset$class,predicted)
  # }
  # # ================================
  # 
  # # # ======== stack classifiers ========
  # Classifiers_stack=list(
  #   Test_Classifier_Stack(stack.glm),
  #   Test_Classifier_Stack(stack.svm),
  #   Test_Classifier_Stack(stack.rf),
  #   Test_Classifier_Stack(stack.xgb)
  #   # Test_Classifier_Stack(stack.xgbLinear)
  # )
  # roc_test_stack=list(
  #   ROC_Test_Stack(stack.glm),
  #   ROC_Test_Stack(stack.svm),
  #   ROC_Test_Stack(stack.rf),
  #   ROC_Test_Stack(stack.xgb)
  #   # ROC_Test_Stack(stack.xgbLinear)
  # )
  # # =======================
  # 
  # AUC_stack=list(
  #   AUC_calc_stack(stack.glm),
  #   AUC_calc_stack(stack.svm),
  #   AUC_calc_stack(stack.rf),
  #   AUC_calc_stack(stack.xgb)
  # )
  # 
  # #Final_ROC_results_prob_test_base[[i1]]=list(probabilities_mat_2_test_base)
  # #Final_ROC_results_labels_test_base[[i1]]=list(testSet_labels_2_base)
  # 
  # # # results table for stack models
  # for (i in c(1:4) ){
  #   Results_Table_Stack[1,i] = Classifiers_stack[[i]]$overall[1]*100   # accurancy
  #   Results_Table_Stack[2,i] = Classifiers_stack[[i]]$overall[2]*100      # kappa
  #   Results_Table_Stack[3,i] =  Classifiers_stack[[i]]$byClass[5]*100  # precision
  #   Results_Table_Stack[4,i] = Classifiers_stack[[i]]$byClass[6]*100  # recall
  #   Results_Table_Stack[5,i] = Classifiers_stack[[i]]$byClass[1]*100  # sens
  #   Results_Table_Stack[6,i] = Classifiers_stack[[i]]$byClass[2]*100   #spec
  #   Results_Table_Stack[7,i] =Classifiers_stack[[i]]$table[1,1] # TrPp
  #   Results_Table_Stack[8,i] =Classifiers_stack[[i]]$table[1,2] # FN
  #   Results_Table_Stack[9,i] =Classifiers_stack[[i]]$table[2,1] # FP
  #   Results_Table_Stack[10,i] =Classifiers_stack[[i]]$table[2,2] # TN
  #   Results_Table_Stack[11,i] = Classifiers_stack[[i]]$byClass[7]*100   #F1
  #   Results_Table_Stack[12,i] = mcc(TP=Results_Table_Stack[7,i], FP= Results_Table_Stack[9,i], TN=Results_Table_Stack[10,i], FN= Results_Table_Stack[8,i]) # Matthews
  #   Results_Table_Stack[13,i] = AUC_stack[[i]]
  # }
  # # 
  # # # # ROC - Test - stack
  # # for (i in c(1:length(roc_test_stack))) {
  # #   probabilities_mat_2_test_stack[i]=list(rbind(probabilities_mat_test_base,roc_test_stack[[i]][[1]]))
  # #   testSet_labels_2_stack[i]=list( c(testSet_labels_stack,roc_test_stack[[i]][[2]]))
  # # }
  # 
  # print('Stack results in Test')
  # print(Results_Table_Stack)
  # 
  # saveRDS(roc_test_stack,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/stack_test_predictions_dataset_',dataset_i,'.rds'))
  # write.table(Results_Table_Stack,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/stack_test_results_dataset_',dataset_i,'.txt'))
  # 
  
} # close loop for datasets

