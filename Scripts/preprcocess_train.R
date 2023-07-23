
# # ------------------------- Inhibitors -------------------------------------
# # CYP1A2
# outputfile_CYP1A2='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP1A2/New_data/New_files/inhibitors/final/Innhibitors_SDF_ph.sdf'
# 
# cyp1a2_init_ids=read.delim('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP1A2/New_data/New_files/inhibitors/final/Inhibitors_duplicates_removed.txt',header = F)
# cyp1a2_init_ids=cyp1a2_init_ids[,-1]
# cyp1a2_new_ids=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP1A2/New_data/New_files/inhibitors/final/inhibitors_new_ids2.txt')
# colnames(cyp1a2_new_ids)[1]='ids'
# cyp1a2_new_ids=cyp1a2_new_ids[!duplicated(cyp1a2_new_ids$ids),]
# cyp1a2_new_ids=as.data.frame(cyp1a2_new_ids)
# colnames(cyp1a2_new_ids)[1]='ids'
# 
# cyp1a2_ifps_inh=read.csv('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/IFPs_files/cyp1A2_train_inh_fps.csv')
# 
# # get the index of the molecule from the interaction fingerprints
# ids=cyp1a2_ifps_inh$X
# # reomve the suffix .pdbqt
# ids_1=substr(ids,1,nchar(ids)-6)
# # convert the characters to numeric
# ids_2=as.numeric(ids_1)
# # sort the molecules indexies 
# ids_3=sort(ids_2)
# # create a sequence of length 5745 numbers - length(cyp1a2_init_ids) in order to find the missing indexies from the molecules
# idx_seq=c(1:length(cyp1a2_init_ids))
# 
# missing=setdiff(idx_seq,ids_3)
# 
# # Sort the initial ifps table based on the molecule index
# cyp1a2_ifps_inh_sorted=cyp1a2_ifps_inh[order(as.numeric(substr(cyp1a2_ifps_inh$X,1,nchar(cyp1a2_ifps_inh$X)-6 )) ),]
# # inserting NA row 
# new_cyp1a2_ifps_inh <- berryFunctions::insertRows(cyp1a2_ifps_inh_sorted, missing , new = NA)
# 
# new_cyp1a2_ifps_inh2=cbind(cyp1a2_init_ids,new_cyp1a2_ifps_inh)
# colnames(new_cyp1a2_ifps_inh2)[1]='ids'
# 
# new_cyp1a2_ifps_inh3=dplyr::inner_join(new_cyp1a2_ifps_inh2, cyp1a2_new_ids)
# saveRDS(new_cyp1a2_ifps_inh3,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP1A2_inh_train.rds')
# 
# # CYP2A6
# outputfile_CYP2A6='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2A6/New_data/inhibitors/Innhibitors_SDF_ph.sdf'
# 
# cyp2a6_init_ids=read.delim('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2A6/New_data/inhibitors/Inhibitors_duplicates_removed.txt',header = F)
# cyp2a6_init_ids=cyp2a6_init_ids[,-1]
# # cyp2a6_new_ids=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2A6/New_data/inhibitors/inhibitors_new_ids2.txt')
# # colnames(cyp2a6_new_ids)[1]='ids'
# # cyp2a6_new_ids=cyp2a6_new_ids[!duplicated(cyp2a6_new_ids$ids),]
# # cyp2a6_new_ids=as.data.frame(cyp2a6_new_ids)
# # colnames(cyp2a6_new_ids)[1]='ids'
# 
# cyp2a6_ifps_inh=read.csv('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/IFPs_files/cyp2A6_train_inh_fps.csv')
# 
# # ---- No missing ----
# # # get the index of the molecule from the interaction fingerprints
# # ids=cyp2a6_ifps_inh$X
# # # reomve the suffix .pdbqt
# # ids_1=substr(ids,1,nchar(ids)-6)
# # # convert the characters to numeric
# # ids_2=as.numeric(ids_1)
# # # sort the molecules indexies 
# # ids_3=sort(ids_2)
# # # create a sequence of length 4925 numbers - length(cyp3a4_init_ids) in order to find the missing indexies from the molecules
# # idx_seq=c(1:length(cyp2a6_init_ids))
# # missing=setdiff(idx_seq,ids_3)
# 
# # Sort the initial ifps table based on the molecule index
# cyp2a6_ifps_inh_sorted=cyp2a6_ifps_inh[order(as.numeric(substr(cyp2a6_ifps_inh$X,1,nchar(cyp2a6_ifps_inh$X)-6 )) ),]
# # create a datfame with NA values to be added to the missing fingerprints
# #NA_rows=matrix(NA,ncol = 16386,nrow=1)
# #NA_rows=as.data.frame(NA_rows)
# #colnames(NA_rows)=colnames(cyp2a6_ifps_inh_sorted)
# # inserting NA row 
# #new_cyp2a6_ifps_inh <- berryFunctions::insertRows(cyp2a6_ifps_inh_sorted, missing , new = NA)
# 
# #new_cyp2a6_ifps_inh2=cbind(cyp2a6_init_ids,new_cyp2a6_ifps_inh)
# #colnames(new_cyp2a6_ifps_inh2)[1]='ids'
# 
# #new_cyp2a6_ifps_inh3=dplyr::inner_join(new_cyp2a6_ifps_inh2, cyp2a6_new_ids)
# 
# new_cyp2a6_ifps_inh2=cbind(cyp2a6_init_ids,cyp2a6_ifps_inh_sorted)
# 
# saveRDS(new_cyp2a6_ifps_inh2,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP2A6_inh_train.rds')
# 
# # CYP2B6
# outputfile_CYP2B6='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2B6/New_data/inhibitors/Innhibitors_SDF_ph.sdf'
# 
# cyp2b6_init_ids=read.delim('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2B6/New_data/inhibitors/Inhibitors_duplicates_removed.txt',header = F)
# cyp2b6_init_ids=cyp2b6_init_ids[,-1]
# # cyp2a6_new_ids=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2A6/New_data/inhibitors/inhibitors_new_ids2.txt')
# # colnames(cyp2a6_new_ids)[1]='ids'
# # cyp2a6_new_ids=cyp2a6_new_ids[!duplicated(cyp2a6_new_ids$ids),]
# # cyp2a6_new_ids=as.data.frame(cyp2a6_new_ids)
# # colnames(cyp2a6_new_ids)[1]='ids'
# 
# cyp2b6_ifps_inh=read.csv('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/IFPs_files/cyp2B6_train_inh_fps.csv')
# 
# # ---- No missing ----
# # get the index of the molecule from the interaction fingerprints
# ids=cyp2b6_ifps_inh$X
# # reomve the suffix .pdbqt
# ids_1=substr(ids,1,nchar(ids)-6)
# # convert the characters to numeric
# ids_2=as.numeric(ids_1)
# # sort the molecules indexies
# ids_3=sort(ids_2)
# # create a sequence of length 4925 numbers - length(cyp3a4_init_ids) in order to find the missing indexies from the molecules
# idx_seq=c(1:length(cyp2b6_init_ids))
# missing=setdiff(idx_seq,ids_3)
# 
# # Sort the initial ifps table based on the molecule index
# cyp2b6_ifps_inh_sorted=cyp2b6_ifps_inh[order(as.numeric(substr(cyp2b6_ifps_inh$X,1,nchar(cyp2b6_ifps_inh$X)-6 )) ),]
# # create a datfame with NA values to be added to the missing fingerprints
# #NA_rows=matrix(NA,ncol = 16386,nrow=1)
# #NA_rows=as.data.frame(NA_rows)
# #colnames(NA_rows)=colnames(cyp2a6_ifps_inh_sorted)
# # inserting NA row 
# new_cyp2b6_ifps_inh <- berryFunctions::insertRows(cyp2b6_ifps_inh_sorted, missing , new = NA)
# 
# new_cyp2b6_ifps_inh2=cbind(cyp2b6_init_ids,new_cyp2b6_ifps_inh)
# colnames(new_cyp2b6_ifps_inh2)[1]='ids'
# #new_cyp2a6_ifps_inh3=dplyr::inner_join(new_cyp2a6_ifps_inh2, cyp2a6_new_ids)
# 
# saveRDS(new_cyp2b6_ifps_inh2,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP2B6_inh_train.rds')
# 
# # CYP2C19
# outputfile_CYP2C19='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2C19/Training/inhibitors/Innhibitors_SDF_ph.sdf'
# 
# cyp2c19_init_ids=read.delim('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2C19/Training/inhibitors/Inhibitors_duplicates_removed.txt',header = F)
# cyp2c19_init_ids=cyp2c19_init_ids[,-1]
# cyp2c19_new_ids=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2C19/Training/inhibitors/inhibitors_new_ids2.txt')
# colnames(cyp2c19_new_ids)[1]='ids'
# cyp2c19_new_ids=cyp2c19_new_ids[!duplicated(cyp2c19_new_ids$ids),]
# cyp2c19_new_ids=as.data.frame(cyp2c19_new_ids)
# colnames(cyp2c19_new_ids)[1]='ids'
# 
# cyp2c19_ifps_inh=read.csv('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/IFPs_files/cyp2C19_train_inh_fps.csv')
# 
# # get the index of the molecule from the interaction fingerprints
# ids=cyp2c19_ifps_inh$X
# # reomve the suffix .pdbqt
# ids_1=substr(ids,1,nchar(ids)-6)
# # convert the characters to numeric
# ids_2=as.numeric(ids_1)
# # sort the molecules indexies 
# ids_3=sort(ids_2)
# # create a sequence of length 5745 numbers - length(cyp1a2_init_ids) in order to find the missing indexies from the molecules
# idx_seq=c(1:length(cyp2c19_init_ids))
# 
# missing=setdiff(idx_seq,ids_3)
# 
# # Sort the initial ifps table based on the molecule index
# cyp2c19_ifps_inh_sorted=cyp2c19_ifps_inh[order(as.numeric(substr(cyp2c19_ifps_inh$X,1,nchar(cyp2c19_ifps_inh$X)-6 )) ),]
# # inserting NA row 
# new_cyp2c19_ifps_inh <- berryFunctions::insertRows(cyp2c19_ifps_inh_sorted, missing , new = NA)
# 
# new_cyp2c19_ifps_inh2=cbind(cyp2c19_init_ids,new_cyp2c19_ifps_inh)
# colnames(new_cyp2c19_ifps_inh2)[1]='ids'
# 
# new_cyp2c19_ifps_inh3=dplyr::inner_join(new_cyp2c19_ifps_inh2, cyp2c19_new_ids)
# saveRDS(new_cyp2c19_ifps_inh3,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP2C19_inh_train.rds')
# 
# # CYP2C9
# outputfile_CYP2C9='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2C9/Training/inhibitors/Innhibitors_SDF_ph.sdf'
# 
# cyp2c9_init_ids=read.delim('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2C9/Training/inhibitors/Inhibitors_duplicates_removed.txt',header = F)
# cyp2c9_init_ids=cyp2c9_init_ids[,-1]
# cyp2c9_new_ids=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2C9/Training/inhibitors/inhibitors_new_ids2.txt')
# colnames(cyp2c9_new_ids)[1]='ids'
# cyp2c9_new_ids=cyp2c9_new_ids[!duplicated(cyp2c9_new_ids$ids),]
# cyp2c9_new_ids=as.data.frame(cyp2c9_new_ids)
# colnames(cyp2c9_new_ids)[1]='ids'
# 
# cyp2c9_ifps_inh=read.csv('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/IFPs_files/cyp2C9_train_inh_fps.csv')
# 
# # get the index of the molecule from the interaction fingerprints
# ids=cyp2c9_ifps_inh$X
# # reomve the suffix .pdbqt
# ids_1=substr(ids,1,nchar(ids)-6)
# # convert the characters to numeric
# ids_2=as.numeric(ids_1)
# # sort the molecules indexies 
# ids_3=sort(ids_2)
# # create a sequence of length 5745 numbers - length(cyp1a2_init_ids) in order to find the missing indexies from the molecules
# idx_seq=c(1:length(cyp2c9_init_ids))
# 
# missing=setdiff(idx_seq,ids_3)
# 
# # Sort the initial ifps table based on the molecule index
# cyp2c9_ifps_inh_sorted=cyp2c9_ifps_inh[order(as.numeric(substr(cyp2c9_ifps_inh$X,1,nchar(cyp2c9_ifps_inh$X)-6 )) ),]
# # inserting NA row 
# new_cyp2c9_ifps_inh <- berryFunctions::insertRows(cyp2c9_ifps_inh_sorted, missing , new = NA)
# 
# new_cyp2c9_ifps_inh2=cbind(cyp2c9_init_ids,new_cyp2c9_ifps_inh)
# colnames(new_cyp2c9_ifps_inh2)[1]='ids'
# 
# new_cyp2c9_ifps_inh3=dplyr::inner_join(new_cyp2c9_ifps_inh2, cyp2c9_new_ids)
# saveRDS(new_cyp2c9_ifps_inh3,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP2C9_inh_train.rds')
# 
# # CYP2D6
# outputfile_CYP2D6='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2D6/Training/inhibitors/Innhibitors_SDF_ph.sdf'
# 
# cyp2d6_init_ids=read.delim('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2D6/Training/inhibitors/Inhibitors_duplicates_removed.txt',header = F)
# cyp2d6_init_ids=cyp2d6_init_ids[,-1]
# cyp2d6_new_ids=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2D6/Training/inhibitors/inhibitors_new_ids2.txt')
# colnames(cyp2d6_new_ids)[1]='ids'
# cyp2d6_new_ids=cyp2d6_new_ids[!duplicated(cyp2d6_new_ids$ids),]
# cyp2d6_new_ids=as.data.frame(cyp2d6_new_ids)
# colnames(cyp2d6_new_ids)[1]='ids'
# 
# cyp2d6_ifps_inh=read.csv('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/IFPs_files/cyp2D6_train_inh_fps.csv')
# 
# # get the index of the molecule from the interaction fingerprints
# ids=cyp2d6_ifps_inh$X
# # reomve the suffix .pdbqt
# ids_1=substr(ids,1,nchar(ids)-6)
# # convert the characters to numeric
# ids_2=as.numeric(ids_1)
# # sort the molecules indexies 
# ids_3=sort(ids_2)
# # create a sequence of length 5745 numbers - length(cyp1a2_init_ids) in order to find the missing indexies from the molecules
# idx_seq=c(1:length(cyp2d6_init_ids))
# 
# missing=setdiff(idx_seq,ids_3)
# 
# # Sort the initial ifps table based on the molecule index
# cyp2d6_ifps_inh_sorted=cyp2d6_ifps_inh[order(as.numeric(substr(cyp2d6_ifps_inh$X,1,nchar(cyp2d6_ifps_inh$X)-6 )) ),]
# # inserting NA row 
# new_cyp2d6_ifps_inh <- berryFunctions::insertRows(cyp2d6_ifps_inh_sorted, missing , new = NA)
# 
# new_cyp2d6_ifps_inh2=cbind(cyp2d6_init_ids,new_cyp2d6_ifps_inh)
# colnames(new_cyp2d6_ifps_inh2)[1]='ids'
# 
# new_cyp2d6_ifps_inh3=dplyr::inner_join(new_cyp2d6_ifps_inh2, cyp2d6_new_ids)
# saveRDS(new_cyp2d6_ifps_inh3,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP2D6_inh_train.rds')
# 
# # CYP3A4
# outputfile_CYP3A4='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Training/inhibitors/Innhibitors_SDF_ph.sdf'
# 
# cyp3a4_init_ids=read.delim('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Training/inhibitors/Inhibitors_duplicates_removed.txt',header = F)
# cyp3a4_init_ids=cyp3a4_init_ids[,-1]
# cyp3a4_new_ids=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Training/inhibitors/inhibitors_new_ids2.txt')
# colnames(cyp3a4_new_ids)[1]='ids'
# cyp3a4_new_ids=cyp3a4_new_ids[!duplicated(cyp3a4_new_ids$ids),]
# cyp3a4_new_ids=as.data.frame(cyp3a4_new_ids)
# colnames(cyp3a4_new_ids)[1]='ids'
# 
# cyp3a4_ifps_inh=read.csv('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/IFPs_files/cyp3A4_train_inh_fps.csv')
# 
# # get the index of the molecule from the interaction fingerprints
# ids=cyp3a4_ifps_inh$X
# # reomve the suffix .pdbqt
# ids_1=substr(ids,1,nchar(ids)-6)
# # convert the characters to numeric
# ids_2=as.numeric(ids_1)
# # sort the molecules indexies 
# ids_3=sort(ids_2)
# # create a sequence of length 4925 numbers - length(cyp3a4_init_ids) in order to find the missing indexies from the molecules
# idx_seq=c(1:length(cyp3a4_init_ids))
# 
# missing=setdiff(idx_seq,ids_3)
# 
# 
# # Sort the initial ifps table based on the molecule index
# cyp3a4_ifps_inh_sorted=cyp3a4_ifps_inh[order(as.numeric(substr(cyp3a4_ifps_inh$X,1,nchar(cyp3a4_ifps_inh$X)-6 )) ),]
# # create a datfame with NA values to be added to the missing fingerprints
# NA_rows=matrix(NA,ncol = 16386,nrow=1)
# NA_rows=as.data.frame(NA_rows)
# colnames(NA_rows)=colnames(cyp3a4_ifps_inh_sorted)
# # inserting NA row 
# new_cyp3a4_ifps_inh <- berryFunctions::insertRows(cyp3a4_ifps_inh_sorted, missing , new = NA)
# # new_cyp3a4_ifps_inh=rbind(cyp3a4_ifps_inh_sorted[c(1:702),],NA_rows)
# # new_cyp3a4_ifps_inh=rbind(new_cyp3a4_ifps_inh,cyp3a4_ifps_inh_sorted[c(703:1432),],NA_rows)
# # new_cyp3a4_ifps_inh=rbind(new_cyp3a4_ifps_inh,cyp3a4_ifps_inh_sorted[c(1433:1607),],NA_rows)
# # new_cyp3a4_ifps_inh=rbind(new_cyp3a4_ifps_inh,cyp3a4_ifps_inh_sorted[c(1608:2495),],NA_rows)
# # new_cyp3a4_ifps_inh=rbind(new_cyp3a4_ifps_inh,cyp3a4_ifps_inh_sorted[c(2496:3388),],NA_rows)
# # new_cyp3a4_ifps_inh=rbind(new_cyp3a4_ifps_inh,cyp3a4_ifps_inh_sorted[c(3389:3535),],NA_rows)
# # new_cyp3a4_ifps_inh=rbind(new_cyp3a4_ifps_inh,cyp3a4_ifps_inh_sorted[c(3536:4105),],NA_rows)
# # new_cyp3a4_ifps_inh=rbind(new_cyp3a4_ifps_inh,cyp3a4_ifps_inh_sorted[c(4106:4408),],NA_rows)
# # new_cyp3a4_ifps_inh=rbind(new_cyp3a4_ifps_inh,cyp3a4_ifps_inh_sorted[c(4409:4917),])
# 
# 
# new_cyp3a4_ifps_inh2=cbind(cyp3a4_init_ids,new_cyp3a4_ifps_inh)
# colnames(new_cyp3a4_ifps_inh2)[1]='ids'
# 
# new_cyp3a4_ifps_inh3=dplyr::inner_join(new_cyp3a4_ifps_inh2, cyp3a4_new_ids)
# saveRDS(new_cyp3a4_ifps_inh3,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP3A4_inh_train.rds')
# 
# # ------------------------- Noninhibitors -------------------------------------
# # CYP1A2
# outputfile_CYP1A2='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP1A2/New_data/New_files/noninhibitors/final/Noninnhibitors_SDF_ph.sdf'
# 
# cyp1a2_init_ids=read.delim('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP1A2/New_data/New_files/noninhibitors/final/Noninhibitors_duplicates_removed.txt',header = F)
# cyp1a2_init_ids=cyp1a2_init_ids[,-1]
# cyp1a2_new_ids=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP1A2/New_data/New_files/noninhibitors/final/noninhibitors_new_ids2.txt')
# colnames(cyp1a2_new_ids)[1]='ids'
# cyp1a2_new_ids=cyp1a2_new_ids[!duplicated(cyp1a2_new_ids$ids),]
# cyp1a2_new_ids=as.data.frame(cyp1a2_new_ids)
# colnames(cyp1a2_new_ids)[1]='ids'
# 
# cyp1a2_ifps_non=read.csv('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/IFPs_files/cyp1A2_train_noninh_fps.csv')
# 
# # get the index of the molecule from the interaction fingerprints
# ids=cyp1a2_ifps_non$X
# # reomve the suffix .pdbqt
# ids_1=substr(ids,1,nchar(ids)-6)
# # convert the characters to numeric
# ids_2=as.numeric(ids_1)
# # sort the molecules indexies 
# ids_3=sort(ids_2)
# # create a sequence of length 4925 numbers in order to find the missing indexies from the molecules
# idx_seq=c(1:length(cyp1a2_init_ids))
# 
# missing=setdiff(idx_seq,ids_3)
# 
# # Sort the initial ifps table based on the molecule index
# cyp1a2_ifps_non_sorted=cyp1a2_ifps_non[order(as.numeric(substr(cyp1a2_ifps_non$X,1,nchar(cyp1a2_ifps_non$X)-6 )) ),]
# # create a datfame with NA values to be added to the missing fingerprints
# # NA_rows=matrix(NA,ncol = 16386,nrow=1)
# # NA_rows=as.data.frame(NA_rows)
# # colnames(NA_rows)=colnames(cyp3a4_ifps_non_sorted)
# 
# # inserting NA row 
# new_cyp1a2_ifps_non <- berryFunctions::insertRows(cyp1a2_ifps_non_sorted, missing , new = NA)
# 
# new_cyp1a2_ifps_non2=cbind(cyp1a2_init_ids,new_cyp1a2_ifps_non)
# colnames(new_cyp1a2_ifps_non2)[1]='ids'
# 
# new_cyp1a2_ifps_non3=dplyr::inner_join(new_cyp1a2_ifps_non2, cyp1a2_new_ids)
# saveRDS(new_cyp1a2_ifps_non3,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP1A2_non_train.rds')
# 
# # CYP2A6
# outputfile_CYP2A6='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2A6/New_data/noninhibitors/Noninnhibitors_SDF_ph.sdf'
# 
# cyp2a6_init_ids=read.delim('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2A6/New_data/noninhibitors/Noninhibitors_duplicates_removed.txt',header = F)
# cyp2a6_init_ids=cyp2a6_init_ids[,-1]
# ## remove index 361, 467, 493, 520, 522 # not processed in 3D
# ##cyp2a6_init_ids=cyp2a6_init_ids[-c(361, 467, 493, 520, 522)]
# #cyp2a6_new_ids=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Training/noninhibitors/noninhibitors_new_ids2.txt')
# # colnames(cyp2a6_new_ids)[1]='ids'
# # cyp2a6_new_ids=cyp3a4_new_ids[!duplicated(cyp3a4_new_ids$ids),]
# # cyp3a4_new_ids=as.data.frame(cyp3a4_new_ids)
# # colnames(cyp3a4_new_ids)[1]='ids'
# 
# cyp2a6_ifps_non=read.csv('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/IFPs_files/cyp2A6_train_noninh_fps.csv')
# 
# # # get the index of the molecule from the interaction fingerprints
# ids=cyp2a6_ifps_non$X
# # reomve the suffix .pdbqt
# ids_1=substr(ids,1,nchar(ids)-6)
# # convert the characters to numeric
# ids_2=as.numeric(ids_1)
# # sort the molecules indexies
# ids_3=sort(ids_2)
# # create a sequence of length 4925 numbers in order to find the missing indexies from the molecules
# idx_seq=c(1:717) # 717 the molecules after duplicates removal
# #idx_seq=idx_seq[-c(361, 467, 493, 520, 522)] # remove those that could not generate 3d
# missing=setdiff(idx_seq,ids_3)
# 
# # Sort the initial ifps table based on the molecule index
# cyp2a6_ifps_non_sorted=cyp2a6_ifps_non[order(as.numeric(substr(cyp2a6_ifps_non$X,1,nchar(cyp2a6_ifps_non$X)-6 )) ),]
# # create a datfame with NA values to be added to the missing fingerprints
# # NA_rows=matrix(NA,ncol = 16386,nrow=1)
# # NA_rows=as.data.frame(NA_rows)
# # colnames(NA_rows)=colnames(cyp3a4_ifps_non_sorted)
# 
# # inserting NA row 
# new_cyp2a6_ifps_non <- berryFunctions::insertRows(cyp2a6_ifps_non_sorted, missing , new = NA)
# which(is.na(new_cyp2a6_ifps_non$X))
# new_cyp2a6_ifps_non2=cbind(cyp2a6_init_ids,new_cyp2a6_ifps_non)
# colnames(new_cyp2a6_ifps_non2)[1]='ids'
# 
# #new_cyp2a6_ifps_non3=dplyr::inner_join(new_cyp2a6_ifps_non2, cyp2a6_init_ids)
# saveRDS(new_cyp2a6_ifps_non2,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP2A6_non_train.rds')
# 
# # CYP2B6
# outputfile_CYP2B6='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2B6/New_data/noninhibitors/Noninnhibitors_SDF_ph.sdf'
# 
# cyp2b6_init_ids=read.delim('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2B6/New_data/noninhibitors/Noninhibitors_duplicates_removed.txt',header = F)
# cyp2b6_init_ids=cyp2b6_init_ids[,-1]
# # cyp2a6_new_ids=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Training/noninhibitors/noninhibitors_new_ids2.txt')
# # colnames(cyp2a6_new_ids)[1]='ids'
# # cyp2a6_new_ids=cyp3a4_new_ids[!duplicated(cyp3a4_new_ids$ids),]
# # cyp3a4_new_ids=as.data.frame(cyp3a4_new_ids)
# # colnames(cyp3a4_new_ids)[1]='ids'
# 
# cyp2b6_ifps_non=read.csv('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/IFPs_files/cyp2B6_train_noninh_fps.csv')
# 
# # # get the index of the molecule from the interaction fingerprints
# ids=cyp2b6_ifps_non$X
# # reomve the suffix .pdbqt
# ids_1=substr(ids,1,nchar(ids)-6)
# # convert the characters to numeric
# ids_2=as.numeric(ids_1)
# # sort the molecules indexies
# ids_3=sort(ids_2)
# # create a sequence of length 4925 numbers in order to find the missing indexies from the molecules
# idx_seq=c(1:length(cyp2b6_init_ids))
# missing=setdiff(idx_seq,ids_3)
# 
# # Sort the initial ifps table based on the molecule index
# cyp2b6_ifps_non_sorted=cyp2b6_ifps_non[order(as.numeric(substr(cyp2b6_ifps_non$X,1,nchar(cyp2b6_ifps_non$X)-6 )) ),]
# # create a datfame with NA values to be added to the missing fingerprints
# # NA_rows=matrix(NA,ncol = 16386,nrow=1)
# # NA_rows=as.data.frame(NA_rows)
# # colnames(NA_rows)=colnames(cyp3a4_ifps_non_sorted)
# 
# # inserting NA row 
# new_cyp2b6_ifps_non <- berryFunctions::insertRows(cyp2b6_ifps_non_sorted, missing , new = NA)
# 
# new_cyp2b6_ifps_non2=cbind(cyp2b6_init_ids,new_cyp2b6_ifps_non)
# colnames(new_cyp2b6_ifps_non2)[1]='ids'
# 
# #new_cyp2a6_ifps_non3=dplyr::inner_join(new_cyp2a6_ifps_non2, cyp2a6_init_ids)
# saveRDS(new_cyp2b6_ifps_non2,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP2B6_non_train.rds')
# 
# # CYP2C19
# outputfile_CYP2C19='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2C19/Training/noninhibitors/Noninnhibitors_SDF_ph.sdf'
# 
# cyp2c19_init_ids=read.delim('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2C19/Training/noninhibitors/Noninhibitors_duplicates_removed.txt',header = F)
# cyp2c19_init_ids=cyp2c19_init_ids[,-1]
# cyp2c19_new_ids=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2C19/Training/noninhibitors/noninhibitors_new_ids2.txt')
# colnames(cyp2c19_new_ids)[1]='ids'
# cyp2c19_new_ids=cyp2c19_new_ids[!duplicated(cyp2c19_new_ids$ids),]
# cyp2c19_new_ids=as.data.frame(cyp2c19_new_ids)
# colnames(cyp2c19_new_ids)[1]='ids'
# 
# cyp2c19_ifps_non=read.csv('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/IFPs_files/cyp2C19_train_noninh_fps.csv')
# 
# # get the index of the molecule from the interaction fingerprints
# ids=cyp2c19_ifps_non$X
# # reomve the suffix .pdbqt
# ids_1=substr(ids,1,nchar(ids)-6)
# # convert the characters to numeric
# ids_2=as.numeric(ids_1)
# # sort the molecules indexies 
# ids_3=sort(ids_2)
# # create a sequence of length 4925 numbers in order to find the missing indexies from the molecules
# idx_seq=c(1:length(cyp2c19_init_ids))
# 
# missing=setdiff(idx_seq,ids_3)
# 
# # Sort the initial ifps table based on the molecule index
# cyp2c19_ifps_non_sorted=cyp2c19_ifps_non[order(as.numeric(substr(cyp2c19_ifps_non$X,1,nchar(cyp2c19_ifps_non$X)-6 )) ),]
# # create a datfame with NA values to be added to the missing fingerprints
# # NA_rows=matrix(NA,ncol = 16386,nrow=1)
# # NA_rows=as.data.frame(NA_rows)
# # colnames(NA_rows)=colnames(cyp3a4_ifps_non_sorted)
# 
# # inserting NA row 
# new_cyp2c19_ifps_non <- berryFunctions::insertRows(cyp2c19_ifps_non_sorted, missing , new = NA)
# 
# new_cyp2c19_ifps_non2=cbind(cyp2c19_init_ids,new_cyp2c19_ifps_non)
# colnames(new_cyp2c19_ifps_non2)[1]='ids'
# 
# new_cyp2c19_ifps_non3=dplyr::inner_join(new_cyp2c19_ifps_non2, cyp2c19_new_ids)
# saveRDS(new_cyp2c19_ifps_non3,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP2C19_non_train.rds')
# 
# # CYP2C9
# outputfile_CYP2C9='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2C9/Training/noninhibitors/Noninnhibitors_SDF_ph.sdf'
# 
# cyp2c9_init_ids=read.delim('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2C9/Training/noninhibitors/Noninhibitors_duplicates_removed.txt',header = F)
# cyp2c9_init_ids=cyp2c9_init_ids[,-1]
# cyp2c9_new_ids=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2C9/Training/noninhibitors/noninhibitors_new_ids2.txt')
# colnames(cyp2c9_new_ids)[1]='ids'
# cyp2c9_new_ids=cyp2c9_new_ids[!duplicated(cyp2c9_new_ids$ids),]
# cyp2c9_new_ids=as.data.frame(cyp2c9_new_ids)
# colnames(cyp2c9_new_ids)[1]='ids'
# 
# cyp2c9_ifps_non=read.csv('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/IFPs_files/cyp2C9_train_noninh_fps.csv')
# 
# # get the index of the molecule from the interaction fingerprints
# ids=cyp2c9_ifps_non$X
# # reomve the suffix .pdbqt
# ids_1=substr(ids,1,nchar(ids)-6)
# # convert the characters to numeric
# ids_2=as.numeric(ids_1)
# # sort the molecules indexies 
# ids_3=sort(ids_2)
# # create a sequence of length 4925 numbers in order to find the missing indexies from the molecules
# idx_seq=c(1:length(cyp2c9_init_ids))
# 
# missing=setdiff(idx_seq,ids_3)
# 
# # Sort the initial ifps table based on the molecule index
# cyp2c9_ifps_non_sorted=cyp2c9_ifps_non[order(as.numeric(substr(cyp2c9_ifps_non$X,1,nchar(cyp2c9_ifps_non$X)-6 )) ),]
# # create a datfame with NA values to be added to the missing fingerprints
# # NA_rows=matrix(NA,ncol = 16386,nrow=1)
# # NA_rows=as.data.frame(NA_rows)
# # colnames(NA_rows)=colnames(cyp3a4_ifps_non_sorted)
# 
# # inserting NA row 
# new_cyp2c9_ifps_non <- berryFunctions::insertRows(cyp2c9_ifps_non_sorted, missing , new = NA)
# 
# new_cyp2c9_ifps_non2=cbind(cyp2c9_init_ids,new_cyp2c9_ifps_non)
# colnames(new_cyp2c9_ifps_non2)[1]='ids'
# 
# new_cyp2c9_ifps_non3=dplyr::inner_join(new_cyp2c9_ifps_non2, cyp2c9_new_ids)
# saveRDS(new_cyp2c9_ifps_non3,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP2C9_non_train.rds')
# 
# # CYP2D6
# outputfile_CYP2D6='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2D6/Training/noninhibitors/Noninnhibitors_SDF_ph.sdf'
# 
# cyp2d6_init_ids=read.delim('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2D6/Training/noninhibitors/Noninhibitors_duplicates_removed.txt',header = F)
# cyp2d6_init_ids=cyp2d6_init_ids[,-1]
# cyp2d6_new_ids=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2D6/Training/noninhibitors/noninhibitors_new_ids2.txt')
# colnames(cyp2d6_new_ids)[1]='ids'
# cyp2d6_new_ids=cyp2d6_new_ids[!duplicated(cyp2d6_new_ids$ids),]
# cyp2d6_new_ids=as.data.frame(cyp2d6_new_ids)
# colnames(cyp2d6_new_ids)[1]='ids'
# 
# cyp2d6_ifps_non=read.csv('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/IFPs_files/cyp2D6_train_noninh_fps.csv')
# 
# # get the index of the molecule from the interaction fingerprints
# ids=cyp2d6_ifps_non$X
# # reomve the suffix .pdbqt
# ids_1=substr(ids,1,nchar(ids)-6)
# # convert the characters to numeric
# ids_2=as.numeric(ids_1)
# # sort the molecules indexies 
# ids_3=sort(ids_2)
# # create a sequence of length 4925 numbers in order to find the missing indexies from the molecules
# idx_seq=c(1:length(cyp2d6_init_ids))
# 
# missing=setdiff(idx_seq,ids_3)
# 
# # Sort the initial ifps table based on the molecule index
# cyp2d6_ifps_non_sorted=cyp2d6_ifps_non[order(as.numeric(substr(cyp2d6_ifps_non$X,1,nchar(cyp2d6_ifps_non$X)-6 )) ),]
# # create a datfame with NA values to be added to the missing fingerprints
# # NA_rows=matrix(NA,ncol = 16386,nrow=1)
# # NA_rows=as.data.frame(NA_rows)
# # colnames(NA_rows)=colnames(cyp3a4_ifps_non_sorted)
# 
# # inserting NA row 
# new_cyp2d6_ifps_non <- berryFunctions::insertRows(cyp2d6_ifps_non_sorted, missing , new = NA)
# 
# new_cyp2d6_ifps_non2=cbind(cyp2d6_init_ids,new_cyp2d6_ifps_non)
# colnames(new_cyp2d6_ifps_non2)[1]='ids'
# 
# new_cyp2d6_ifps_non3=dplyr::inner_join(new_cyp2d6_ifps_non2, cyp2d6_new_ids)
# saveRDS(new_cyp2d6_ifps_non3,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP2D6_non_train.rds')
# 
# # CYP3A4
# outputfile_CYP3A4='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Training/noninhibitors/Noninnhibitors_SDF_ph.sdf'
# 
# cyp3a4_init_ids=read.delim('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Training/noninhibitors/Noninhibitors_duplicates_removed.txt',header = F)
# cyp3a4_init_ids=cyp3a4_init_ids[,-1]
# cyp3a4_new_ids=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Training/noninhibitors/noninhibitors_new_ids2.txt')
# colnames(cyp3a4_new_ids)[1]='ids'
# cyp3a4_new_ids=cyp3a4_new_ids[!duplicated(cyp3a4_new_ids$ids),]
# cyp3a4_new_ids=as.data.frame(cyp3a4_new_ids)
# colnames(cyp3a4_new_ids)[1]='ids'
# 
# cyp3a4_ifps_non=read.csv('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/IFPs_files/cyp3A4_train_noninh_fps.csv')
# 
# # get the index of the molecule from the interaction fingerprints
# ids=cyp3a4_ifps_non$X
# # reomve the suffix .pdbqt
# ids_1=substr(ids,1,nchar(ids)-6)
# # convert the characters to numeric
# ids_2=as.numeric(ids_1)
# # sort the molecules indexies 
# ids_3=sort(ids_2)
# # create a sequence of length 4925 numbers in order to find the missing indexies from the molecules
# idx_seq=c(1:6491)
# 
# missing=setdiff(idx_seq,ids_3)
# 
# # Sort the initial ifps table based on the molecule index
# cyp3a4_ifps_non_sorted=cyp3a4_ifps_non[order(as.numeric(substr(cyp3a4_ifps_non$X,1,nchar(cyp3a4_ifps_non$X)-6 )) ),]
# # create a datfame with NA values to be added to the missing fingerprints
# # NA_rows=matrix(NA,ncol = 16386,nrow=1)
# # NA_rows=as.data.frame(NA_rows)
# # colnames(NA_rows)=colnames(cyp3a4_ifps_non_sorted)
# 
# # inserting NA row 
# new_cyp3a4_ifps_non <- berryFunctions::insertRows(cyp3a4_ifps_non_sorted, missing , new = NA)
# 
# new_cyp3a4_ifps_non2=cbind(cyp3a4_init_ids,new_cyp3a4_ifps_non)
# colnames(new_cyp3a4_ifps_non2)[1]='ids'
# 
# new_cyp3a4_ifps_non3=dplyr::inner_join(new_cyp3a4_ifps_non2, cyp3a4_new_ids)
# saveRDS(new_cyp3a4_ifps_non3,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP3A4_non_train.rds')




# ========= New Dockings for CYP1A2 - smaller box ==============

# ------------------------- Inhibitors -------------------------------------
# # CYP1A2
# outputfile_CYP1A2='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP1A2/New_data/New_files/inhibitors/final/Innhibitors_SDF_ph.sdf'
# 
# cyp1a2_init_ids=read.delim('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP1A2/New_data/New_files/inhibitors/final/Inhibitors_duplicates_removed.txt',header = F)
# cyp1a2_init_ids=cyp1a2_init_ids[,-1]
# cyp1a2_new_ids=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP1A2/New_data/New_files/inhibitors/final/inhibitors_new_ids2.txt')
# colnames(cyp1a2_new_ids)[1]='ids'
# cyp1a2_new_ids=cyp1a2_new_ids[!duplicated(cyp1a2_new_ids$ids),]
# cyp1a2_new_ids=as.data.frame(cyp1a2_new_ids)
# colnames(cyp1a2_new_ids)[1]='ids'
# 
# cyp1a2_ifps_inh=read.csv('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/IFPs_files/cyp1A2_train_inh_fps_small.csv')
# 
# # get the index of the molecule from the interaction fingerprints
# ids=cyp1a2_ifps_inh$X
# # reomve the suffix .pdbqt
# ids_1=substr(ids,1,nchar(ids)-6)
# # convert the characters to numeric
# ids_2=as.numeric(ids_1)
# # sort the molecules indexies 
# ids_3=sort(ids_2)
# # create a sequence of length 5745 numbers - length(cyp1a2_init_ids) in order to find the missing indexies from the molecules
# idx_seq=c(1:length(cyp1a2_init_ids))
# 
# missing=setdiff(idx_seq,ids_3)
# 
# # Sort the initial ifps table based on the molecule index
# cyp1a2_ifps_inh_sorted=cyp1a2_ifps_inh[order(as.numeric(substr(cyp1a2_ifps_inh$X,1,nchar(cyp1a2_ifps_inh$X)-6 )) ),]
# # inserting NA row 
# new_cyp1a2_ifps_inh <- berryFunctions::insertRows(cyp1a2_ifps_inh_sorted, missing , new = NA)
# 
# new_cyp1a2_ifps_inh2=cbind(cyp1a2_init_ids,new_cyp1a2_ifps_inh)
# colnames(new_cyp1a2_ifps_inh2)[1]='ids'
# 
# new_cyp1a2_ifps_inh3=dplyr::inner_join(new_cyp1a2_ifps_inh2, cyp1a2_new_ids)
# saveRDS(new_cyp1a2_ifps_inh3,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP1A2_inh_train_small.rds')

# CYP2A6 - smaller box
outputfile_CYP2A6='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2A6/New_data/inhibitors/Innhibitors_SDF_ph.sdf'

cyp2a6_init_ids=read.delim('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2A6/New_data/inhibitors/Inhibitors_duplicates_removed.txt',header = F)
cyp2a6_init_ids=cyp2a6_init_ids[,-1]
# cyp2a6_new_ids=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2A6/New_data/inhibitors/inhibitors_new_ids2.txt')
# colnames(cyp2a6_new_ids)[1]='ids'
# cyp2a6_new_ids=cyp2a6_new_ids[!duplicated(cyp2a6_new_ids$ids),]
# cyp2a6_new_ids=as.data.frame(cyp2a6_new_ids)
# colnames(cyp2a6_new_ids)[1]='ids'

cyp2a6_ifps_inh=read.csv('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/IFPs_files/cyp2A6_train_inh_fps_small.csv')

# ---- No missing ----
# # get the index of the molecule from the interaction fingerprints
# ids=cyp2a6_ifps_inh$X
# # reomve the suffix .pdbqt
# ids_1=substr(ids,1,nchar(ids)-6)
# # convert the characters to numeric
# ids_2=as.numeric(ids_1)
# # sort the molecules indexies
# ids_3=sort(ids_2)
# # create a sequence of length 4925 numbers - length(cyp3a4_init_ids) in order to find the missing indexies from the molecules
# idx_seq=c(1:length(cyp2a6_init_ids))
# missing=setdiff(idx_seq,ids_3)

# Sort the initial ifps table based on the molecule index
cyp2a6_ifps_inh_sorted=cyp2a6_ifps_inh[order(as.numeric(substr(cyp2a6_ifps_inh$X,1,nchar(cyp2a6_ifps_inh$X)-6 )) ),]
# create a datfame with NA values to be added to the missing fingerprints
#NA_rows=matrix(NA,ncol = 16386,nrow=1)
#NA_rows=as.data.frame(NA_rows)
#colnames(NA_rows)=colnames(cyp2a6_ifps_inh_sorted)
# inserting NA row
#new_cyp2a6_ifps_inh <- berryFunctions::insertRows(cyp2a6_ifps_inh_sorted, missing , new = NA)

#new_cyp2a6_ifps_inh2=cbind(cyp2a6_init_ids,new_cyp2a6_ifps_inh)
#colnames(new_cyp2a6_ifps_inh2)[1]='ids'

#new_cyp2a6_ifps_inh3=dplyr::inner_join(new_cyp2a6_ifps_inh2, cyp2a6_new_ids)

new_cyp2a6_ifps_inh2=cbind(cyp2a6_init_ids,cyp2a6_ifps_inh_sorted)

saveRDS(new_cyp2a6_ifps_inh2,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP2A6_inh_train_small.rds')

# CYP2B6 - new PDB code, no mutation, smaller box
outputfile_CYP2B6='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2B6/New_data/inhibitors/Innhibitors_SDF_ph.sdf'

cyp2b6_init_ids=read.delim('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2B6/New_data/inhibitors/Inhibitors_duplicates_removed.txt',header = F)
cyp2b6_init_ids=cyp2b6_init_ids[,-1]
# cyp2a6_new_ids=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2A6/New_data/inhibitors/inhibitors_new_ids2.txt')
# colnames(cyp2a6_new_ids)[1]='ids'
# cyp2a6_new_ids=cyp2a6_new_ids[!duplicated(cyp2a6_new_ids$ids),]
# cyp2a6_new_ids=as.data.frame(cyp2a6_new_ids)
# colnames(cyp2a6_new_ids)[1]='ids'

cyp2b6_ifps_inh=read.csv('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/IFPs_files/cyp2B6_train_inh_fps_small.csv')

# ---- No missing ----
# get the index of the molecule from the interaction fingerprints
ids=cyp2b6_ifps_inh$X
# reomve the suffix .pdbqt
ids_1=substr(ids,1,nchar(ids)-6)
# convert the characters to numeric
ids_2=as.numeric(ids_1)
# sort the molecules indexies
ids_3=sort(ids_2)
# create a sequence of length 4925 numbers - length(cyp3a4_init_ids) in order to find the missing indexies from the molecules
idx_seq=c(1:length(cyp2b6_init_ids))
missing=setdiff(idx_seq,ids_3)

# Sort the initial ifps table based on the molecule index
cyp2b6_ifps_inh_sorted=cyp2b6_ifps_inh[order(as.numeric(substr(cyp2b6_ifps_inh$X,1,nchar(cyp2b6_ifps_inh$X)-6 )) ),]
# create a datfame with NA values to be added to the missing fingerprints
#NA_rows=matrix(NA,ncol = 16386,nrow=1)
#NA_rows=as.data.frame(NA_rows)
#colnames(NA_rows)=colnames(cyp2a6_ifps_inh_sorted)
# inserting NA row
new_cyp2b6_ifps_inh <- berryFunctions::insertRows(cyp2b6_ifps_inh_sorted, missing , new = NA)

new_cyp2b6_ifps_inh2=cbind(cyp2b6_init_ids,new_cyp2b6_ifps_inh)
colnames(new_cyp2b6_ifps_inh2)[1]='ids'
#new_cyp2a6_ifps_inh3=dplyr::inner_join(new_cyp2a6_ifps_inh2, cyp2a6_new_ids)

saveRDS(new_cyp2b6_ifps_inh2,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP2B6_inh_train_small.rds')

# CYP2D6 - new PDB code, no mutation
outputfile_CYP2D6='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2D6/Training/inhibitors/Innhibitors_SDF_ph.sdf'

cyp2d6_init_ids=read.delim('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2D6/Training/inhibitors/Inhibitors_duplicates_removed.txt',header = F)
cyp2d6_init_ids=cyp2d6_init_ids[,-1]
cyp2d6_new_ids=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2D6/Training/inhibitors/inhibitors_new_ids2.txt')
colnames(cyp2d6_new_ids)[1]='ids'
cyp2d6_new_ids=cyp2d6_new_ids[!duplicated(cyp2d6_new_ids$ids),]
cyp2d6_new_ids=as.data.frame(cyp2d6_new_ids)
colnames(cyp2d6_new_ids)[1]='ids'

cyp2d6_ifps_inh=read.csv('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/IFPs_files/cyp2D6_train_inh_fps_small.csv')

# get the index of the molecule from the interaction fingerprints
ids=cyp2d6_ifps_inh$X
# reomve the suffix .pdbqt
ids_1=substr(ids,1,nchar(ids)-6)
# convert the characters to numeric
ids_2=as.numeric(ids_1)
# sort the molecules indexies
ids_3=sort(ids_2)
# create a sequence of length 5745 numbers - length(cyp1a2_init_ids) in order to find the missing indexies from the molecules
idx_seq=c(1:length(cyp2d6_init_ids))

missing=setdiff(idx_seq,ids_3)

# Sort the initial ifps table based on the molecule index
cyp2d6_ifps_inh_sorted=cyp2d6_ifps_inh[order(as.numeric(substr(cyp2d6_ifps_inh$X,1,nchar(cyp2d6_ifps_inh$X)-6 )) ),]
# inserting NA row
new_cyp2d6_ifps_inh <- berryFunctions::insertRows(cyp2d6_ifps_inh_sorted, missing , new = NA)

new_cyp2d6_ifps_inh2=cbind(cyp2d6_init_ids,new_cyp2d6_ifps_inh)
colnames(new_cyp2d6_ifps_inh2)[1]='ids'

new_cyp2d6_ifps_inh3=dplyr::inner_join(new_cyp2d6_ifps_inh2, cyp2d6_new_ids)
saveRDS(new_cyp2d6_ifps_inh3,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP2D6_inh_train_small.rds')

# ------------------------- Noninhibitors -------------------------------------
# # CYP1A2
# outputfile_CYP1A2='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP1A2/New_data/New_files/noninhibitors/final/Noninnhibitors_SDF_ph.sdf'
# 
# cyp1a2_init_ids=read.delim('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP1A2/New_data/New_files/noninhibitors/final/Noninhibitors_duplicates_removed.txt',header = F)
# cyp1a2_init_ids=cyp1a2_init_ids[,-1]
# cyp1a2_new_ids=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP1A2/New_data/New_files/noninhibitors/final/noninhibitors_new_ids2.txt')
# colnames(cyp1a2_new_ids)[1]='ids'
# cyp1a2_new_ids=cyp1a2_new_ids[!duplicated(cyp1a2_new_ids$ids),]
# cyp1a2_new_ids=as.data.frame(cyp1a2_new_ids)
# colnames(cyp1a2_new_ids)[1]='ids'
# 
# cyp1a2_ifps_non=read.csv('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/IFPs_files/cyp1A2_train_noninh_fps_small.csv')
# 
# # get the index of the molecule from the interaction fingerprints
# ids=cyp1a2_ifps_non$X
# # reomve the suffix .pdbqt
# ids_1=substr(ids,1,nchar(ids)-6)
# # convert the characters to numeric
# ids_2=as.numeric(ids_1)
# # sort the molecules indexies 
# ids_3=sort(ids_2)
# # create a sequence of length 4925 numbers in order to find the missing indexies from the molecules
# idx_seq=c(1:length(cyp1a2_init_ids))
# 
# missing=setdiff(idx_seq,ids_3)
# 
# # Sort the initial ifps table based on the molecule index
# cyp1a2_ifps_non_sorted=cyp1a2_ifps_non[order(as.numeric(substr(cyp1a2_ifps_non$X,1,nchar(cyp1a2_ifps_non$X)-6 )) ),]
# # create a datfame with NA values to be added to the missing fingerprints
# # NA_rows=matrix(NA,ncol = 16386,nrow=1)
# # NA_rows=as.data.frame(NA_rows)
# # colnames(NA_rows)=colnames(cyp3a4_ifps_non_sorted)
# 
# # inserting NA row 
# new_cyp1a2_ifps_non <- berryFunctions::insertRows(cyp1a2_ifps_non_sorted, missing , new = NA)
# 
# new_cyp1a2_ifps_non2=cbind(cyp1a2_init_ids,new_cyp1a2_ifps_non)
# colnames(new_cyp1a2_ifps_non2)[1]='ids'
# 
# new_cyp1a2_ifps_non3=dplyr::inner_join(new_cyp1a2_ifps_non2, cyp1a2_new_ids)
# saveRDS(new_cyp1a2_ifps_non3,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP1A2_non_train_small.rds')

# CYP2A6 - smaller box
outputfile_CYP2A6='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2A6/New_data/noninhibitors/Noninnhibitors_SDF_ph.sdf'

cyp2a6_init_ids=read.delim('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2A6/New_data/noninhibitors/Noninhibitors_duplicates_removed.txt',header = F)
cyp2a6_init_ids=cyp2a6_init_ids[,-1]
## remove index 361, 467, 493, 520, 522 # not processed in 3D
##cyp2a6_init_ids=cyp2a6_init_ids[-c(361, 467, 493, 520, 522)]
#cyp2a6_new_ids=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Training/noninhibitors/noninhibitors_new_ids2.txt')
# colnames(cyp2a6_new_ids)[1]='ids'
# cyp2a6_new_ids=cyp3a4_new_ids[!duplicated(cyp3a4_new_ids$ids),]
# cyp3a4_new_ids=as.data.frame(cyp3a4_new_ids)
# colnames(cyp3a4_new_ids)[1]='ids'

cyp2a6_ifps_non=read.csv('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/IFPs_files/cyp2A6_train_noninh_fps_small.csv')

# # get the index of the molecule from the interaction fingerprints
ids=cyp2a6_ifps_non$X
# reomve the suffix .pdbqt
ids_1=substr(ids,1,nchar(ids)-6)
# convert the characters to numeric
ids_2=as.numeric(ids_1)
# sort the molecules indexies
ids_3=sort(ids_2)
# create a sequence of length 4925 numbers in order to find the missing indexies from the molecules
idx_seq=c(1:717) # 717 the molecules after duplicates removal
#idx_seq=idx_seq[-c(361, 467, 493, 520, 522)] # remove those that could not generate 3d
missing=setdiff(idx_seq,ids_3)

# Sort the initial ifps table based on the molecule index
cyp2a6_ifps_non_sorted=cyp2a6_ifps_non[order(as.numeric(substr(cyp2a6_ifps_non$X,1,nchar(cyp2a6_ifps_non$X)-6 )) ),]
# create a datfame with NA values to be added to the missing fingerprints
# NA_rows=matrix(NA,ncol = 16386,nrow=1)
# NA_rows=as.data.frame(NA_rows)
# colnames(NA_rows)=colnames(cyp3a4_ifps_non_sorted)

# inserting NA row
new_cyp2a6_ifps_non <- berryFunctions::insertRows(cyp2a6_ifps_non_sorted, missing , new = NA)
which(is.na(new_cyp2a6_ifps_non$X))
new_cyp2a6_ifps_non2=cbind(cyp2a6_init_ids,new_cyp2a6_ifps_non)
colnames(new_cyp2a6_ifps_non2)[1]='ids'

#new_cyp2a6_ifps_non3=dplyr::inner_join(new_cyp2a6_ifps_non2, cyp2a6_init_ids)
saveRDS(new_cyp2a6_ifps_non2,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP2A6_non_train_small.rds')

# CYP2B6 - new PDB, no mutation, smaller box
outputfile_CYP2B6='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2B6/New_data/noninhibitors/Noninnhibitors_SDF_ph.sdf'

cyp2b6_init_ids=read.delim('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2B6/New_data/noninhibitors/Noninhibitors_duplicates_removed.txt',header = F)
cyp2b6_init_ids=cyp2b6_init_ids[,-1]
# cyp2a6_new_ids=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Training/noninhibitors/noninhibitors_new_ids2.txt')
# colnames(cyp2a6_new_ids)[1]='ids'
# cyp2a6_new_ids=cyp3a4_new_ids[!duplicated(cyp3a4_new_ids$ids),]
# cyp3a4_new_ids=as.data.frame(cyp3a4_new_ids)
# colnames(cyp3a4_new_ids)[1]='ids'

cyp2b6_ifps_non=read.csv('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/IFPs_files/cyp2B6_train_noninh_fps_small.csv')

# # get the index of the molecule from the interaction fingerprints
ids=cyp2b6_ifps_non$X
# reomve the suffix .pdbqt
ids_1=substr(ids,1,nchar(ids)-6)
# convert the characters to numeric
ids_2=as.numeric(ids_1)
# sort the molecules indexies
ids_3=sort(ids_2)
# create a sequence of length 4925 numbers in order to find the missing indexies from the molecules
idx_seq=c(1:length(cyp2b6_init_ids))
missing=setdiff(idx_seq,ids_3)

# Sort the initial ifps table based on the molecule index
cyp2b6_ifps_non_sorted=cyp2b6_ifps_non[order(as.numeric(substr(cyp2b6_ifps_non$X,1,nchar(cyp2b6_ifps_non$X)-6 )) ),]
# create a datfame with NA values to be added to the missing fingerprints
# NA_rows=matrix(NA,ncol = 16386,nrow=1)
# NA_rows=as.data.frame(NA_rows)
# colnames(NA_rows)=colnames(cyp3a4_ifps_non_sorted)

# inserting NA row
new_cyp2b6_ifps_non <- berryFunctions::insertRows(cyp2b6_ifps_non_sorted, missing , new = NA)

new_cyp2b6_ifps_non2=cbind(cyp2b6_init_ids,new_cyp2b6_ifps_non)
colnames(new_cyp2b6_ifps_non2)[1]='ids'

#new_cyp2a6_ifps_non3=dplyr::inner_join(new_cyp2a6_ifps_non2, cyp2a6_init_ids)
saveRDS(new_cyp2b6_ifps_non2,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP2B6_non_train_small.rds')


# CYP2D6 - new PDB code, no mutation
outputfile_CYP2D6='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2D6/Training/noninhibitors/Noninnhibitors_SDF_ph.sdf'

cyp2d6_init_ids=read.delim('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2D6/Training/noninhibitors/Noninhibitors_duplicates_removed.txt',header = F)
cyp2d6_init_ids=cyp2d6_init_ids[,-1]
cyp2d6_new_ids=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2D6/Training/noninhibitors/noninhibitors_new_ids2.txt')
colnames(cyp2d6_new_ids)[1]='ids'
cyp2d6_new_ids=cyp2d6_new_ids[!duplicated(cyp2d6_new_ids$ids),]
cyp2d6_new_ids=as.data.frame(cyp2d6_new_ids)
colnames(cyp2d6_new_ids)[1]='ids'

cyp2d6_ifps_non=read.csv('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/IFPs_files/cyp2D6_train_noninh_fps_small.csv')

# get the index of the molecule from the interaction fingerprints
ids=cyp2d6_ifps_non$X
# reomve the suffix .pdbqt
ids_1=substr(ids,1,nchar(ids)-6)
# convert the characters to numeric
ids_2=as.numeric(ids_1)
# sort the molecules indexies
ids_3=sort(ids_2)
# create a sequence of length 4925 numbers in order to find the missing indexies from the molecules
idx_seq=c(1:length(cyp2d6_init_ids))

missing=setdiff(idx_seq,ids_3)

# Sort the initial ifps table based on the molecule index
cyp2d6_ifps_non_sorted=cyp2d6_ifps_non[order(as.numeric(substr(cyp2d6_ifps_non$X,1,nchar(cyp2d6_ifps_non$X)-6 )) ),]
# create a datfame with NA values to be added to the missing fingerprints
# NA_rows=matrix(NA,ncol = 16386,nrow=1)
# NA_rows=as.data.frame(NA_rows)
# colnames(NA_rows)=colnames(cyp3a4_ifps_non_sorted)

# inserting NA row
new_cyp2d6_ifps_non <- berryFunctions::insertRows(cyp2d6_ifps_non_sorted, missing , new = NA)

new_cyp2d6_ifps_non2=cbind(cyp2d6_init_ids,new_cyp2d6_ifps_non)
colnames(new_cyp2d6_ifps_non2)[1]='ids'

new_cyp2d6_ifps_non3=dplyr::inner_join(new_cyp2d6_ifps_non2, cyp2d6_new_ids)
saveRDS(new_cyp2d6_ifps_non3,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP2D6_non_train_small.rds')




