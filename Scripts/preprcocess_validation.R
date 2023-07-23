
# # ------------------------- Inhibitors -------------------------------------
# 
# # CYP1A2
# outputfile_CYP1A2='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP1A2/New_data/New_files/Validation/inhibitors/final/Innhibitors_SDF_ph.sdf'
# 
# cyp1a2_init_ids=read.delim('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP1A2/New_data/New_files/Validation/inhibitors/Inhibitors_duplicates_removed.txt',header = F)
# cyp1a2_init_ids=cyp1a2_init_ids[,-1]
# cyp1a2_new_ids=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP1A2/New_data/New_files/Validation/inhibitors/inhibitors_new_ids2.txt')
# colnames(cyp1a2_new_ids)[1]='ids'
# cyp1a2_new_ids=cyp1a2_new_ids[!duplicated(cyp1a2_new_ids$ids),]
# cyp1a2_new_ids=as.data.frame(cyp1a2_new_ids)
# colnames(cyp1a2_new_ids)[1]='ids'
# 
# cyp1a2_ifps_inh=read.csv('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/IFPs_files/cyp1A2_val_inh_fps.csv')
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
# saveRDS(new_cyp1a2_ifps_inh3,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP1A2_inh_val.rds')
# 
# # CYP2C19
# outputfile_CYP2C19='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2C19/Validation/inhibitors/Innhibitors_SDF_ph.sdf'
# 
# cyp2c19_init_ids=read.delim('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2C19/Validation/inhibitors/Inhibitors_duplicates_removed.txt',header = F)
# cyp2c19_init_ids=cyp2c19_init_ids[,-1]
# cyp2c19_new_ids=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2C19/Validation/inhibitors/inhibitors_new_ids2.txt')
# colnames(cyp2c19_new_ids)[1]='ids'
# cyp2c19_new_ids=cyp2c19_new_ids[!duplicated(cyp2c19_new_ids$ids),]
# cyp2c19_new_ids=as.data.frame(cyp2c19_new_ids)
# colnames(cyp2c19_new_ids)[1]='ids'
# 
# cyp2c19_ifps_inh=read.csv('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/IFPs_files/cyp2C19_val_inh_fps.csv')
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
# # ----------- No missing found -------------
# # inserting NA row 
# #new_cyp2c19_ifps_inh <- berryFunctions::insertRows(cyp2c19_ifps_inh_sorted, missing , new = NA)
# 
# new_cyp2c19_ifps_inh2=cbind(cyp2c19_init_ids,cyp2c19_ifps_inh_sorted)
# colnames(new_cyp2c19_ifps_inh2)[1]='ids'
# 
# #new_cyp2c19_ifps_inh3=dplyr::inner_join(new_cyp2c19_ifps_inh2, cyp2c19_new_ids)
# saveRDS(new_cyp2c19_ifps_inh2,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP2C19_inh_val.rds')
# 
# # CYP2C9
# outputfile_CYP2C9='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2C9/Validation/inhibitors/Innhibitors_SDF_ph.sdf'
# 
# cyp2c9_init_ids=read.delim('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2C9/Validation/inhibitors/Inhibitors_duplicates_removed.txt',header = F)
# cyp2c9_init_ids=cyp2c9_init_ids[,-1]
# cyp2c9_new_ids=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2C9/Validation/inhibitors/inhibitors_new_ids2.txt')
# colnames(cyp2c9_new_ids)[1]='ids'
# cyp2c9_new_ids=cyp2c9_new_ids[!duplicated(cyp2c9_new_ids$ids),]
# cyp2c9_new_ids=as.data.frame(cyp2c9_new_ids)
# colnames(cyp2c9_new_ids)[1]='ids'
# 
# cyp2c9_ifps_inh=read.csv('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/IFPs_files/cyp2C9_val_inh_fps.csv')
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
# # ----- no missing found ------
# #new_cyp2c9_ifps_inh <- berryFunctions::insertRows(cyp2c9_ifps_inh_sorted, missing , new = NA)
# 
# new_cyp2c9_ifps_inh2=cbind(cyp2c9_init_ids,cyp2c9_ifps_inh_sorted)
# colnames(new_cyp2c9_ifps_inh2)[1]='ids'
# 
# #new_cyp2c9_ifps_inh3=dplyr::inner_join(new_cyp2c9_ifps_inh2, cyp2c9_new_ids)
# saveRDS(new_cyp2c9_ifps_inh2,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP2C9_inh_val.rds')
# 
# # CYP2D6
# outputfile_CYP2D6='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2D6/Validation/inhibitors/Innhibitors_SDF_ph.sdf'
# 
# cyp2d6_init_ids=read.delim('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2D6/Validation/inhibitors/Inhibitors_duplicates_removed.txt',header = F)
# cyp2d6_init_ids=cyp2d6_init_ids[,-1]
# cyp2d6_new_ids=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2D6/Validation/inhibitors/inhibitors_new_ids2.txt')
# colnames(cyp2d6_new_ids)[1]='ids'
# cyp2d6_new_ids=cyp2d6_new_ids[!duplicated(cyp2d6_new_ids$ids),]
# cyp2d6_new_ids=as.data.frame(cyp2d6_new_ids)
# colnames(cyp2d6_new_ids)[1]='ids'
# 
# cyp2d6_ifps_inh=read.csv('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/IFPs_files/cyp2D6_val_inh_fps.csv')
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
# saveRDS(new_cyp2d6_ifps_inh3,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP2D6_inh_val.rds')
# 
# # CYP3A4
# outputfile_CYP3A4='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Validation/inhibitors/Innhibitors_SDF_ph.sdf'
# 
# cyp3a4_init_ids=read.delim('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Validation/inhibitors/Inhibitors_duplicates_removed.txt',header = F)
# cyp3a4_init_ids=cyp3a4_init_ids[,-1]
# cyp3a4_new_ids=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Validation/inhibitors/inhibitors_new_ids2.txt')
# colnames(cyp3a4_new_ids)[1]='ids'
# cyp3a4_new_ids=cyp3a4_new_ids[!duplicated(cyp3a4_new_ids$ids),]
# cyp3a4_new_ids=as.data.frame(cyp3a4_new_ids)
# colnames(cyp3a4_new_ids)[1]='ids'
# 
# cyp3a4_ifps_inh=read.csv('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/IFPs_files/cyp3A4_val_inh_fps.csv')
# 
# # get the index of the molecule from the interaction fingerprints
# ids=cyp3a4_ifps_inh$X
# # reomve the suffix .pdbqt
# ids_1=substr(ids,1,nchar(ids)-6)
# # convert the characters to numeric
# ids_2=as.numeric(ids_1)
# # sort the molecules indexies 
# ids_3=sort(ids_2)
# # create a sequence of length 4925 numbers in order to find the missing indexies from the molecules
# idx_seq=c(1:920)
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
# #
# # inserting NA row 
# new_cyp3a4_ifps_inh <- berryFunctions::insertRows(cyp3a4_ifps_inh_sorted, missing , new = NA)
# 
# new_cyp3a4_ifps_inh2=cbind(cyp3a4_init_ids,new_cyp3a4_ifps_inh)
# colnames(new_cyp3a4_ifps_inh2)[1]='ids'
# 
# new_cyp3a4_ifps_inh3=dplyr::inner_join(new_cyp3a4_ifps_inh2, cyp3a4_new_ids)
# saveRDS(new_cyp3a4_ifps_inh3,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP3A4_inh_val.rds')
# 
# # ------------------------- Noninhibitors -------------------------------------
# # CYP1A2
# outputfile_CYP1A2='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP1A2/New_data/New_files/Validation/noninhibitors/Noninnhibitors_SDF_ph.sdf'
# 
# cyp1a2_init_ids=read.delim('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP1A2/New_data/New_files/Validation/noninhibitors/Noninhibitors_duplicates_removed.txt',header = F)
# cyp1a2_init_ids=cyp1a2_init_ids[,-1]
# cyp1a2_new_ids=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP1A2/New_data/New_files/Validation/noninhibitors/noninhibitors_new_ids2.txt')
# colnames(cyp1a2_new_ids)[1]='ids'
# cyp1a2_new_ids=cyp1a2_new_ids[!duplicated(cyp1a2_new_ids$ids),]
# cyp1a2_new_ids=as.data.frame(cyp1a2_new_ids)
# colnames(cyp1a2_new_ids)[1]='ids'
# 
# cyp1a2_ifps_non=read.csv('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/IFPs_files/cyp1A2_val_noninh_fps.csv')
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
# saveRDS(new_cyp1a2_ifps_non3,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP1A2_non_val.rds')
# 
# # CYP2C19
# outputfile_CYP2C19='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2C19/Validation/noninhibitors/Noninnhibitors_SDF_ph.sdf'
# 
# cyp2c19_init_ids=read.delim('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2C19/Validation/noninhibitors/Noninhibitors_duplicates_removed.txt',header = F)
# cyp2c19_init_ids=cyp2c19_init_ids[,-1]
# cyp2c19_new_ids=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2C19/Validation/noninhibitors/noninhibitors_new_ids2.txt')
# colnames(cyp2c19_new_ids)[1]='ids'
# cyp2c19_new_ids=cyp2c19_new_ids[!duplicated(cyp2c19_new_ids$ids),]
# cyp2c19_new_ids=as.data.frame(cyp2c19_new_ids)
# colnames(cyp2c19_new_ids)[1]='ids'
# 
# cyp2c19_ifps_non=read.csv('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/IFPs_files/cyp2C19_val_noninh_fps.csv')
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
# saveRDS(new_cyp2c19_ifps_non3,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP2C19_non_val.rds')
# 
# # CYP2C9
# outputfile_CYP2C9='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2C9/Validation/noninhibitors/Noninnhibitors_SDF_ph.sdf'
# 
# cyp2c9_init_ids=read.delim('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2C9/Validation/noninhibitors/Noninhibitors_duplicates_removed.txt',header = F)
# cyp2c9_init_ids=cyp2c9_init_ids[,-1]
# cyp2c9_new_ids=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2C9/Validation/noninhibitors/noninhibitors_new_ids2.txt')
# colnames(cyp2c9_new_ids)[1]='ids'
# cyp2c9_new_ids=cyp2c9_new_ids[!duplicated(cyp2c9_new_ids$ids),]
# cyp2c9_new_ids=as.data.frame(cyp2c9_new_ids)
# colnames(cyp2c9_new_ids)[1]='ids'
# 
# cyp2c9_ifps_non=read.csv('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/IFPs_files/cyp2C9_val_noninh_fps.csv')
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
# saveRDS(new_cyp2c9_ifps_non3,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP2C9_non_val.rds')
# 
# # CYP2D6
# outputfile_CYP2D6='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2D6/Validation/noninhibitors/Noninnhibitors_SDF_ph.sdf'
# 
# cyp2d6_init_ids=read.delim('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2D6/Validation/noninhibitors/Noninhibitors_duplicates_removed.txt',header = F)
# cyp2d6_init_ids=cyp2d6_init_ids[,-1]
# cyp2d6_new_ids=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2D6/Validation/noninhibitors/noninhibitors_new_ids2.txt')
# colnames(cyp2d6_new_ids)[1]='ids'
# cyp2d6_new_ids=cyp2d6_new_ids[!duplicated(cyp2d6_new_ids$ids),]
# cyp2d6_new_ids=as.data.frame(cyp2d6_new_ids)
# colnames(cyp2d6_new_ids)[1]='ids'
# 
# cyp2d6_ifps_non=read.csv('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/IFPs_files/cyp2D6_val_noninh_fps.csv')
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
# saveRDS(new_cyp2d6_ifps_non3,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP2D6_non_val.rds')
# 
# # CYP3A4
# outputfile_CYP3A4='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Validation/noninhibitors/Noninnhibitors_SDF_ph.sdf'
# 
# cyp3a4_init_ids=read.delim('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Validation/noninhibitors/Noninhibitors_duplicates_removed.txt',header = F)
# cyp3a4_init_ids=cyp3a4_init_ids[,-1]
# cyp3a4_new_ids=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP3A4/Validation/noninhibitors/noninhibitors_new_ids2.txt')
# colnames(cyp3a4_new_ids)[1]='ids'
# cyp3a4_new_ids=cyp3a4_new_ids[!duplicated(cyp3a4_new_ids$ids),]
# cyp3a4_new_ids=as.data.frame(cyp3a4_new_ids)
# colnames(cyp3a4_new_ids)[1]='ids'
# 
# cyp3a4_ifps_non=read.csv('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/IFPs_files/cyp3A4_val_noninh_fps.csv')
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
# idx_seq=c(1:1537)
# 
# missing=setdiff(idx_seq,ids_3)
# 
# 
# # Sort the initial ifps table based on the molecule index
# cyp3a4_ifps_non_sorted=cyp3a4_ifps_non[order(as.numeric(substr(cyp3a4_ifps_non$X,1,nchar(cyp3a4_ifps_non$X)-6 )) ),]
# # create a datfame with NA values to be added to the missing fingerprints
# NA_rows=matrix(NA,ncol = 16386,nrow=1)
# NA_rows=as.data.frame(NA_rows)
# colnames(NA_rows)=colnames(cyp3a4_ifps_non_sorted)
# 
# # inserting NA row 
# new_cyp3a4_ifps_non <- berryFunctions::insertRows(cyp3a4_ifps_non_sorted, missing , new = NA)
# 
# new_cyp3a4_ifps_non2=cbind(cyp3a4_init_ids,new_cyp3a4_ifps_non)
# colnames(new_cyp3a4_ifps_non2)[1]='ids'
# 
# new_cyp3a4_ifps_non3=dplyr::inner_join(new_cyp3a4_ifps_non2, cyp3a4_new_ids)
# saveRDS(new_cyp3a4_ifps_non3,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP3A4_non_val.rds') 



# ========= New Dockings for CYP1A2 - smaller box ==============

# ------------------------- Inhibitors -------------------------------------
# # CYP1A2
# outputfile_CYP1A2='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP1A2/New_data/New_files/Validation/inhibitors/final/Innhibitors_SDF_ph.sdf'
# 
# cyp1a2_init_ids=read.delim('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP1A2/New_data/New_files/Validation/inhibitors/Inhibitors_duplicates_removed.txt',header = F)
# cyp1a2_init_ids=cyp1a2_init_ids[,-1]
# cyp1a2_new_ids=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP1A2/New_data/New_files/Validation/inhibitors/inhibitors_new_ids2.txt')
# colnames(cyp1a2_new_ids)[1]='ids'
# cyp1a2_new_ids=cyp1a2_new_ids[!duplicated(cyp1a2_new_ids$ids),]
# cyp1a2_new_ids=as.data.frame(cyp1a2_new_ids)
# colnames(cyp1a2_new_ids)[1]='ids'
# 
# cyp1a2_ifps_inh=read.csv('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/IFPs_files/cyp1A2_val_inh_fps_small.csv')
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
# saveRDS(new_cyp1a2_ifps_inh3,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP1A2_inh_val_small.rds')

# CYP2D6 - new PDB code, no mutations
outputfile_CYP2D6='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2D6/Validation/inhibitors/Innhibitors_SDF_ph.sdf'

cyp2d6_init_ids=read.delim('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2D6/Validation/inhibitors/Inhibitors_duplicates_removed.txt',header = F)
cyp2d6_init_ids=cyp2d6_init_ids[,-1]
cyp2d6_new_ids=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2D6/Validation/inhibitors/inhibitors_new_ids2.txt')
colnames(cyp2d6_new_ids)[1]='ids'
cyp2d6_new_ids=cyp2d6_new_ids[!duplicated(cyp2d6_new_ids$ids),]
cyp2d6_new_ids=as.data.frame(cyp2d6_new_ids)
colnames(cyp2d6_new_ids)[1]='ids'

cyp2d6_ifps_inh=read.csv('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/IFPs_files/cyp2D6_val_inh_fps_small.csv')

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
saveRDS(new_cyp2d6_ifps_inh3,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP2D6_inh_val_small.rds')


# ------------------------- Noninhibitors -------------------------------------
# # CYP1A2
# outputfile_CYP1A2='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP1A2/New_data/New_files/Validation/noninhibitors/Noninnhibitors_SDF_ph.sdf'
# 
# cyp1a2_init_ids=read.delim('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP1A2/New_data/New_files/Validation/noninhibitors/Noninhibitors_duplicates_removed.txt',header = F)
# cyp1a2_init_ids=cyp1a2_init_ids[,-1]
# cyp1a2_new_ids=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP1A2/New_data/New_files/Validation/noninhibitors/noninhibitors_new_ids2.txt')
# colnames(cyp1a2_new_ids)[1]='ids'
# cyp1a2_new_ids=cyp1a2_new_ids[!duplicated(cyp1a2_new_ids$ids),]
# cyp1a2_new_ids=as.data.frame(cyp1a2_new_ids)
# colnames(cyp1a2_new_ids)[1]='ids'
# 
# cyp1a2_ifps_non=read.csv('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/IFPs_files/cyp1A2_val_noninh_fps_small.csv')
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
# saveRDS(new_cyp1a2_ifps_non3,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP1A2_non_val_small.rds')

# CYP2D6 - new PDB code, no mutation
outputfile_CYP2D6='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2D6/Validation/noninhibitors/Noninnhibitors_SDF_ph.sdf'

cyp2d6_init_ids=read.delim('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2D6/Validation/noninhibitors/Noninhibitors_duplicates_removed.txt',header = F)
cyp2d6_init_ids=cyp2d6_init_ids[,-1]
cyp2d6_new_ids=read.table('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/data/CYP2D6/Validation/noninhibitors/noninhibitors_new_ids2.txt')
colnames(cyp2d6_new_ids)[1]='ids'
cyp2d6_new_ids=cyp2d6_new_ids[!duplicated(cyp2d6_new_ids$ids),]
cyp2d6_new_ids=as.data.frame(cyp2d6_new_ids)
colnames(cyp2d6_new_ids)[1]='ids'

cyp2d6_ifps_non=read.csv('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/IFPs_files/cyp2D6_val_noninh_fps_small.csv')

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
saveRDS(new_cyp2d6_ifps_non3,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP2D6_non_val_small.rds')



