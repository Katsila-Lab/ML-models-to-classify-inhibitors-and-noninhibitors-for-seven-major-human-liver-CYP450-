library(caret)
library(mltools)
library(caretEnsemble)
library(pROC)
library(gbm)

# ========= Prepare TRAINING data =========
print('Training data loading')
# # ==================== Inhibitors ====================
# ----- interaction fingerprints -----
ifps_inh=readRDS('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP1A2_inh_train.rds')
# get the indexes of the molecules that have no interaction fingerprint - not calculated due to docking error
ifps_inh_na_idx=which(is.na(ifps_inh$X))
# remove the NA rows if any
if(length(ifps_inh_na_idx)==0){ifps_inh=ifps_inh}else{ifps_inh=ifps_inh[-ifps_inh_na_idx,]}
ifps_inh=ifps_inh[,-c(1,2)]

# ==================== Noninhibitors ====================
# ----- inetraction fingerprints -----
ifps_non=readRDS('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/ML_ready_data/CYP1A2_non_train.rds')
# get the indexes of the molecules that have no interaction fingerprint - not calculated due to docking error
ifps_non_na_idx=which(is.na(ifps_non$X))
# remove the NA rows if any
if(length(ifps_non_na_idx)==0){ifps_non=ifps_non}else{ifps_non=ifps_non[-ifps_non_na_idx,]}
ifps_non=ifps_non[,-c(1,2)]

# split the data in training and external test set
# positive class
train_inh_po=round(0.7*dim(ifps_inh)[1])
train_inh_idx=sample(nrow(ifps_inh), size=train_inh_po, replace = F)
train_inh_dat=ifps_inh[train_inh_idx,]
test_inh_dat=ifps_inh[-train_inh_idx,]

# negative class
train_non_po=round(0.7*dim(ifps_non)[1])
train_non_idx=sample(nrow(ifps_non), size=train_non_po, replace = F)
train_non_dat=ifps_non[train_non_idx,]
test_non_dat=ifps_non[-train_non_idx,]

# bind negative and positive classes for train and test sets
# super_train=rbind(train_inh_dat,train_non_dat)
# super_test=rbind(test_inh_dat,test_non_dat)
# 
train_class=as.factor(c(rep('inhibiotrs',dim(train_inh_dat)[1]),rep('noninhibiotrs',dim(train_non_dat)[1])))
test_class=as.factor(c(rep('inhibiotrs',dim(test_inh_dat)[1]),rep('noninhibiotrs',dim(test_non_dat)[1])))
# 
# 
# # ----- interaction fingerprints ------
# super_ipfs=super_train
# colnames(super_ipfs)=paste0('inter_',colnames(super_ipfs))
# super_ipfs=super_ipfs[ , apply(super_ipfs, 2, function(x) !any(is.na(x)))]
# 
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
# 
# # RFE feature selection
# # Feature selection on each dataset alone
# ctrl <- rfeControl(functions = rfFuncs,
#                    method = "cv",
#                    number = 5,
#                    verbose = FALSE)
# 
# rfe_subsets = c(100,300,600)
# # interactions fingerprints
# print('rfe ifps')
# ifps_rfe=rfe(low_cor_dat_1,train_class,
#              sizes = rfe_subsets,rfeControl = ctrl)
# ifps_rfe_res=(ifps_rfe[["results"]])
# ifps_rfe_opt=ifps_rfe[["optVariables"]]
# ifps_results_list=list(ifps_rfe_res,ifps_rfe_opt)
# 
# saveRDS(ifps_results_list,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP1A2/testing/ifps_RFE_results_all_combinations.rds'))
# saveRDS(ifps_rfe,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP1A2/testing/ifps_RFE.rds'))
# print(ifps_rfe_res)
# 
# # ----- interaction fingerprints ------
# dataset_1=low_cor_dat_1[,ifps_rfe_opt]
# 
# train_datasets=list(dataset_1)
# 
# train_features=list(colnames(dataset_1) )
# 
# saveRDS(train_datasets,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP1A2/testing/train_datasets.rds')
# saveRDS(train_features,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP1A2/testing/train_features.rds')

train_datasets=readRDS('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP1A2/testing/train_datasets.rds')
train_features=readRDS('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP1A2/testing/train_features.rds')

# ========= Prepare VALIDATION data =========

# ----- interaction fongureprints ------
# super_ifps_test=super_test
# colnames(super_ifps_test)=paste0('inter_',colnames(super_ifps_test))
# 
# dataset_1_test=super_ifps_test[,train_features[[1]] ]
# 
# test_datasets=list(dataset_1_test)
# 
# saveRDS(test_datasets,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP1A2/testing/test_datasets_.rds')

test_datasets= readRDS('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP1A2/testing/test_datasets_.rds')

print('data preparation has finished')

for (dataset_i in c(1:length(train_datasets))) { # 
  
  train_dataset=cbind(train_class,train_datasets[[dataset_i]])
  test_dataset=cbind(test_class,test_datasets[[dataset_i]])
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
  
  Results_Table_Base_train = matrix(data = 0 , nrow = 13 , ncol = 1 ) #'glmStepAIC','stepQDA','xgbDART','PRIM', 'adaboost','deepboost','xgbDART' 'SVM',
  colnames(Results_Table_Base_train) = c('rpart') 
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
  
  Results_Table_Base = matrix(data = 0 , nrow = 13 , ncol = 1 ) #'glmStepAIC','stepQDA','xgbDART','PRIM', 'adaboost','deepboost','xgbDART' 'SVM',
  colnames(Results_Table_Base) = c('rpart') 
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
  algorithmList <- c( 'rpart') #'svmRadial',
  #algorithmList <- c( 'gbm')
  
  seed=10
  set.seed(seed)
  base_models <- caretList(class~., data=Train_dataset, trControl=mytrainControl, methodList=algorithmList)
  # base_results <- resamples(base_models)
  # print('====== Base models Results ====')
  # print(summary(base_results))
  # 
  # saveRDS(summary(base_results),paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP1A2/testing/base_train_results_dataset_',dataset_i,'.rds'))
  
  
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
    Test_Classifier_Base_Train(base_models$rpart)
  )
  roc_test_base_train=list(
    ROC_Test_Base_Train(base_models$rpart)
  )
  
  AUC_base_train=list(
    AUC_calc_base_Train(base_models$rpart)
  )
  
  # Results table for base models train
  for (i in c(1:1) ){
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
  
  write.table(Results_Table_Base_train,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP1A2/testing/base_train_results_dataset_',dataset_i,'.txt') )
  
  saveRDS(roc_test_base_train,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP1A2/testing/base_train_predictions_dataset_',dataset_i,'.rds') )
  
  
  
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
    Test_Classifier_Base(base_models$rpart)
  )
  roc_test_base=list(
    ROC_Test_Base(base_models$rpart)
  )
  
  AUC_base=list(
    AUC_calc_base(base_models$rpart)
  )
  
  Classifiers_Importance=list(
    VarImportance(base_models$rpart)
  )
  
  # Results table for base models test
  for (i in c(1:1) ){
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
  
  write.table(Results_Table_Base,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP1A2/testing/base_test_results_dataset_',dataset_i,'.txt') )
  saveRDS(roc_test_base,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP1A2/testing/base_test_predictions_dataset_',dataset_i,'.rds'))
  saveRDS(Classifiers_Importance,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP1A2/testing/base_preictors_importance_dataset_',dataset_i,'.rds'))
  
  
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

