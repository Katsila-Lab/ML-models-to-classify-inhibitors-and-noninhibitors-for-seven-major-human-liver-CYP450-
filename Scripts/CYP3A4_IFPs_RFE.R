library(caret)
library(mltools)
library(caretEnsemble)
library(pROC)


# load train set 
print("------- load train data --------")
train_datasets=readRDS('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/train_datasets.rds')
train_features=readRDS('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/train_features.rds')

train_class=readRDS('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/train_class.rds')

print('load data')
# interactions fingerprints
ifps_train=train_datasets[[1]]
ifps_train2=cbind(train_class,ifps_train[,train_features[[1]]])

# descriptors
desc_train=train_datasets[[2]]
desc_train2=cbind(train_class,desc_train[,train_features[[2]]])
# fingerprints
fing_train=train_datasets[[6]]
fing_train2=cbind(train_class,fing_train[,train_features[[6]]])

# Feature selection on each dataset alone
ctrl <- rfeControl(functions = rfFuncs,
                   method = "cv",
                   number = 5,
                   verbose = FALSE)

# interactions fingerprints
print('rfe ifps')
ifps_rfe=rfe(ifps_train,train_class,
             sizes = c(5,10,20:50,100,200,300,400,500),rfeControl = ctrl)
ifps_rfe_res=(ifps_rfe[["results"]])
ifps_rfe_opt=ifps_rfe[["optVariables"]]
ifps_results_list=list(ifps_rfe_res,ifps_rfe_opt)
#saveRDS(ifps_results_list,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/RFE_selection/ifps_RFE_results.rds'))
saveRDS(ifps_results_list,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/RFE_selection/ifps_RFE_results_all_combinations.rds'))
saveRDS(ifps_rfe,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/RFE_selection/ifps_RFE.rds'))
print(ifps_rfe_res)

# descriptors
print('rfe desc')
desc_rfe=rfe(desc_train,train_class,
             sizes = c(5,80),rfeControl = ctrl)
             #sizes = c(5,10,20:50,60,70),rfeControl = ctrl)
desc_rfe_res=(desc_rfe[["results"]])
desc_rfe_opt=desc_rfe[["optVariables"]]
desc_results_list=list(desc_rfe_res,desc_rfe_opt)
#saveRDS(desc_results_list,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/RFE_selection/desc_RFE_results.rds'))
saveRDS(desc_results_list,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/RFE_selection/desc_RFE_results_all_combinations.rds'))
saveRDS(desc_rfe,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/RFE_selection/desc_RFE.rds'))
print(desc_rfe_res)

# fingerprints
print('rfe fing')
fing_rfe=rfe(fing_train,train_class,
             sizes = c(5,10,15,20:50,70,90,100,120),rfeControl = ctrl)
fing_rfe_res=(fing_rfe[["results"]])
fing_rfe_opt=fing_rfe[["optVariables"]]
fing_results_list=list(fing_rfe_res,fing_rfe_opt)
#saveRDS(fing_results_list,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/RFE_selection/fing_RFE_results.rds'))
saveRDS(fing_results_list,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/RFE_selection/fing_RFE_results_all_combinations.rds'))
saveRDS(fing_rfe,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/RFE_selection/fing_RFE.rds'))
print(fing_rfe_res)

# # Feature selection on integrated data- RFE features
# train_dataset1=cbind(ifps_train[,ifps_rfe_opt],desc_train[,desc_rfe_opt],fing_train[,fing_rfe_opt])
# print('rfe comb1')
# comb1_rfe=rfe(train_dataset1,train_class,
#               rfeControl = ctrl)
# comb1_rfe_res=(comb1_rfe[["results"]])
# comb1_rfe_opt=comb1_rfe[["optVariables"]]
# comb1_results_list=list(comb1_rfe_res,comb1_rfe_opt)
# saveRDS(comb1_results_list,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/RFE_selection/comb1_RFE_results.rds'))
# print(comb1_rfe_res)
# 
# # Feature selection on integrated data- statistical features
# train_dataset2=cbind(ifps_train[,train_features[[1]]],desc_train[,train_features[[2]]],fing_train[,train_features[[6]]])
# 
# print('rfe comb2')
# comb2_rfe=rfe(train_dataset2,train_class,
#              rfeControl = ctrl)
# comb2_rfe_res=(comb2_rfe[["results"]])
# comb2_rfe_opt=comb2_rfe[["optVariables"]]
# comb2_results_list=list(comb2_rfe_res,comb2_rfe_opt)
# saveRDS(comb2_results_list,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/RFE_selection/comb2_RFE_results.rds'))
# print(comb2_rfe_res)
# 
# 
# ifps_res=readRDS('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/RFE_selection/ifps_RFE_results.rds')
# ifps_opt=ifps_res[[2]][1:16]
# 
# desc_res=readRDS('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/RFE_selection/desc_RFE_results.rds')
# desc_opt=desc_res[[2]][1:16]
# 
# fing_res=readRDS('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/RFE_selection/fing_RFE_results.rds')
# fing_opt=fing_res[[2]][1:16]
# 
# train_dataset3=cbind(ifps_train[,ifps_opt],desc_train[,desc_opt],fing_train[,fing_opt])
# 
# comb3_rfe=rfe(train_dataset3,train_class,
#               sizes = c(5:30,40),
#               rfeControl = ctrl)
