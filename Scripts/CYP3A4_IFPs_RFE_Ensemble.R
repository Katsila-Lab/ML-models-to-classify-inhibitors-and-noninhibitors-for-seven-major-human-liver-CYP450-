library(caret)
library(mltools)
library(caretEnsemble)
library(pROC)


# load train set 
print("------- load train data --------")
train_datasets=readRDS('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/train_datasets.rds')

train_features_ifps=readRDS("~/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/RFE_selection/ifps_RFE_results_all_combinations.rds")
train_features_ifps=train_features_ifps[[2]]
train_features_desc=readRDS("~/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/RFE_selection/desc_RFE_results_all_combinations.rds")
train_features_desc=train_features_desc[[2]]
train_features_fing=readRDS("~/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/RFE_selection/fing_RFE_results_all_combinations.rds")
train_features_fing=train_features_fing[[2]]

train_class=readRDS('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/train_class.rds')

# interactions fingerprints
ifps_train=train_datasets[[1]]
# descriptors
desc_train=train_datasets[[2]]
# fingerprints
fing_train=train_datasets[[6]]

# load test set 
print("------- load test data --------")
test_datasets=readRDS('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/test_datasets_.rds')
test_class=readRDS('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/test_class.rds')

# interactions fingerprints
ifps_test=test_datasets[[1]]
# descriptors
desc_test=test_datasets[[2]]
# fingerprints
fing_test=test_datasets[[6]]


print("------- preprocess the data --------")
# bind the different features for the preprocessing - its applied column wise so its ok
train_dataset=cbind(train_class,ifps_train[,train_features_ifps],desc_train[,train_features_desc],fing_train[,train_features_fing])
test_dataset=cbind(test_class,ifps_test[,train_features_ifps],desc_test[,train_features_desc],fing_test[,train_features_fing])
colnames(test_dataset)[1]='class'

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

# Now split the different types of descriptors/fingerprints

# ----- Training Data -----
# interaction fingerprints
Train_dataset_ifps=Train_dataset[,train_features_ifps]
Train_dataset_ifps=cbind(Train_dataset[,1],Train_dataset_ifps)
colnames(Train_dataset_ifps)[1]='class'
saveRDS(Train_dataset_ifps,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/Multiple_Inputs/RFE/train_ifps.rds')
# descriptors
Train_dataset_desc=Train_dataset[,train_features_desc]
Train_dataset_desc=cbind(Train_dataset[,1],Train_dataset_desc)
colnames(Train_dataset_desc)[1]='class'
saveRDS(Train_dataset_desc,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/Multiple_Inputs/RFE/train_desc.rds')
# fingerprints
Train_dataset_fing=Train_dataset[,train_features_fing]
Train_dataset_fing=cbind(Train_dataset[,1],Train_dataset_fing)
colnames(Train_dataset_fing)[1]='class'
saveRDS(Train_dataset_fing,'/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/Multiple_Inputs/RFE/train_fing.rds')

# ----- Test Data -----
# interaction fingerprints
Test_dataset_ifps=Test_dataset[,train_features_ifps]
Test_dataset_ifps=cbind(Test_dataset[,1],Test_dataset_ifps)
colnames(Test_dataset_ifps)[1]='class'
# descriptors
Test_dataset_desc=Test_dataset[,train_features_desc]
Test_dataset_desc=cbind(Test_dataset[,1],Test_dataset_desc)
colnames(Test_dataset_desc)[1]='class'
# fingerprints
Test_dataset_fing=Test_dataset[,train_features_fing]
Test_dataset_fing=cbind(Test_dataset[,1],Test_dataset_fing)
colnames(Test_dataset_fing)[1]='class'


# ------- initialize variables for storing results --------
# probabilities_mat_test_stack=data.frame()
# probabilities_mat_2_test_stack=list()
# testSet_labels_stack=factor()
# testSet_labels_2_stack=list()

# Final_ROC_results_prob_test_stack=list()
# Final_ROC_results_labels_test_stack=list()

# ----- Create Table for Train Results ------
# table for base models

Results_Table_Base_train = matrix(data = 0 , nrow = 13 , ncol = 3 ) #'glmStepAIC','stepQDA','xgbDART','PRIM', 'adaboost','deepboost','xgbDART' 'SVM',
colnames(Results_Table_Base_train) = c('Interaction_Fing','Descriptors','PubChem_Fing') 
rownames(Results_Table_Base_train)=c('Accuracy' , 'Kappa', 'Sens', 'Spec','Precision' , 'Recall','True Positive',
                                     'False Negative','False Positive','True Negative', 'F1','Matthews', 'AUC'  )

# ----- Create Table for Test Results ------
# table for base models

Results_Table_Base_test = matrix(data = 0 , nrow = 13 , ncol = 3 ) #'glmStepAIC','stepQDA','xgbDART','PRIM', 'adaboost','deepboost','xgbDART' 'SVM',
colnames(Results_Table_Base_test) = c('Interaction_Fing','Descriptors','PubChem_Fing') 
rownames(Results_Table_Base_test)=c('Accuracy' , 'Kappa', 'Sens', 'Spec','Precision' , 'Recall','True Positive',
                                    'False Negative','False Positive','True Negative', 'F1','Matthews', 'AUC'  )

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

print('====== Training Base Models =====')

seed=10
set.seed(seed)

print('Interaction_fingerprints')
set.seed(seed)

inter_base <- train(class~.,data=Train_dataset_ifps, method="xgbLinear", metric="Accuracy", trControl=mytrainControl)
print(inter_base)

print('Descriptors')
set.seed(seed)
desc_base <- train(class~.,data=Train_dataset_desc, method="xgbTree", metric="Accuracy", trControl=mytrainControl)
print(desc_base)

print('PubChem_fingerprints')
set.seed(seed)
fing_base <- train(class~.,data=Train_dataset_fing, method="xgbLinear", metric="Accuracy", trControl=mytrainControl)
print(fing_base)

# ====== Results from the training procedure ======
print('====== Base models Results ====')
results <- resamples(list( interaction_fing=inter_base, descriptors=desc_base, pubchem_fing=fing_base))
print(summary(results))


saveRDS(summary(results),paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/Multiple_Inputs/RFE/base_train_results_dataset.rds'))


Classifier_Base_Train= function(x,y){
  #Results=confusionMatrix(x$pred$pred,x$pred$obs, mode = 'prec_recall') #truth table
  predictions <- predict(x, y) # predict.train
  Results=confusionMatrix(predictions, y$class, mode = 'prec_recall') #truth table
}

ROC_Base_Train=function(x,y){
  # probalities=cbind(x$pred$inhibiotrs,x$pred$noninhibiotrs)
  # test_labels=x$pred$obs
  # results=list(probalities,test_labels)
  # return(results)
  probalities=predict(x, y,type = "prob")
  test_labels=y$class
  results=list(probalities,test_labels)
  return(results)
}

AUC_calc_base_Train=function(x,y){
  #auc_result=auc(x$pred$obs,x$pred$inhibiotrs)
  predicted <- predict(x, y, type="prob")[,'inhibiotrs']
  auc_result=auc( y$class,predicted)
}


# ======== base classifiers Test ========
Classifiers_base_train=list(
  Classifier_Base_Train(inter_base,Train_dataset_ifps),
  Classifier_Base_Train(desc_base,Train_dataset_desc),
  Classifier_Base_Train(fing_base,Train_dataset_fing)
)
roc_base_train=list(
  ROC_Base_Train(inter_base,Train_dataset_ifps),
  ROC_Base_Train(desc_base,Train_dataset_desc),
  ROC_Base_Train(fing_base,Train_dataset_fing)
)

AUC_base_train=list(
  AUC_calc_base_Train(inter_base,Train_dataset_ifps),
  AUC_calc_base_Train(desc_base,Train_dataset_desc),
  AUC_calc_base_Train(fing_base,Train_dataset_fing)
)

# Results table for base models train
for (i in c(1:3) ){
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

write.table(Results_Table_Base_train,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/Multiple_Inputs/RFE/base_train_results.txt') )

saveRDS(roc_base_train,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/Multiple_Inputs/RFE/base_train_predictions.rds') )

Test_Classifier_Base= function(x,y){
  predictions <- predict.train(x, y) # predict.train
  Results=confusionMatrix(predictions, y$class, mode = 'prec_recall') #truth table
}

ROC_Test_Base=function(x,y){
  probalities=predict.train(x, y,type = "prob")
  test_labels=y$class
  results=list(probalities,test_labels)
  return(results)
}

AUC_calc_base_test=function(x,y){
  predicted <- predict(x, y, type="prob")[,'inhibiotrs']
  auc_result=auc( y$class,predicted)
}

# ======== base classifiers Test ========
Classifiers_base_test=list(
  Test_Classifier_Base(inter_base,Test_dataset_ifps),
  Test_Classifier_Base(desc_base,Test_dataset_desc),
  Test_Classifier_Base(fing_base,Test_dataset_fing)
)
roc_test_base=list(
  ROC_Test_Base(inter_base,Test_dataset_ifps),
  ROC_Test_Base(desc_base,Test_dataset_desc),
  ROC_Test_Base(fing_base,Test_dataset_fing)
)

AUC_base_test=list(
  AUC_calc_base_test(inter_base,Test_dataset_ifps),
  AUC_calc_base_test(desc_base,Test_dataset_desc),
  AUC_calc_base_test(fing_base,Test_dataset_fing)
)

# Results table for base models test
for (i in c(1:3) ){
  Results_Table_Base_test[1,i] = Classifiers_base_test[[i]]$overall[1]*100   # accuracy
  Results_Table_Base_test[2,i] = Classifiers_base_test[[i]]$overall[2]*100      # kappa
  Results_Table_Base_test[3,i] =  Classifiers_base_test[[i]]$byClass[5]*100  # precision
  Results_Table_Base_test[4,i] = Classifiers_base_test[[i]]$byClass[6]*100  # recall  
  Results_Table_Base_test[5,i] = Classifiers_base_test[[i]]$byClass[1]*100  # sens
  Results_Table_Base_test[6,i] = Classifiers_base_test[[i]]$byClass[2]*100   #spec
  Results_Table_Base_test[7,i] = Classifiers_base_test[[i]]$table[1,1] # TrPp
  Results_Table_Base_test[8,i] = Classifiers_base_test[[i]]$table[1,2] # FN
  Results_Table_Base_test[9,i] = Classifiers_base_test[[i]]$table[2,1] # FP
  Results_Table_Base_test[10,i] = Classifiers_base_test[[i]]$table[2,2] # TN
  Results_Table_Base_test[11,i] = Classifiers_base_test[[i]]$byClass[7]*100   #F1
  Results_Table_Base_test[12,i] = mcc(TP=Results_Table_Base_test[7,i], FP= Results_Table_Base_test[9,i], TN=Results_Table_Base_test[10,i], FN= Results_Table_Base_test[8,i]) # Matthews
  Results_Table_Base_test[13,i] = AUC_base_test[[i]]
}

print('Base results in test')
print(Results_Table_Base_test)

write.table(Results_Table_Base_test,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/Multiple_Inputs/RFE/base_test_results_dataset.txt') )
saveRDS(roc_test_base,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/Multiple_Inputs/RFE/base_test_predictions.rds'))


# load prediction data for the esnemble algorithms
print('load prediction data for the esnemble algorithms')
# Training data
#base_train_predictions <- readRDS("~/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/Multiple_Inputs/base_train_predictions.rds")
base_train_predictions <- roc_base_train
# interaction fingerprints
inter_pred_train=base_train_predictions[[1]][[1]]
inter_pred_class=base_train_predictions[[1]][[2]]
inter_pred_train=cbind(inter_pred_class,inter_pred_train)
inter_pred_train=as.data.frame(inter_pred_train)
colnames(inter_pred_train)=c('class','inter_inh','inter_non')
inter_pred_train$class=stringr::str_replace_all(inter_pred_train$class,'1','inhibiotrs')
inter_pred_train$class=stringr::str_replace_all(inter_pred_train$class,'2','noninhibiotrs')
inter_pred_train$class=as.factor(inter_pred_train$class)

# descriptors
desc_pred_train=base_train_predictions[[2]][[1]]
desc_pred_class=base_train_predictions[[2]][[2]]
desc_pred_train=cbind(desc_pred_class,desc_pred_train)
desc_pred_train=as.data.frame(desc_pred_train)
colnames(desc_pred_train)=c('class','desc_inh','desc_non')
desc_pred_train$class=stringr::str_replace_all(desc_pred_train$class,'1','inhibiotrs')
desc_pred_train$class=stringr::str_replace_all(desc_pred_train$class,'2','noninhibiotrs')
desc_pred_train$class=as.factor(desc_pred_train$class)

# PubChem Fingerprints
fing_pred_train=base_train_predictions[[3]][[1]]
fing_pred_class=base_train_predictions[[3]][[2]]
fing_pred_train=cbind(fing_pred_class,fing_pred_train)
fing_pred_train=as.data.frame(fing_pred_train)
colnames(fing_pred_train)=c('class','fing_inh','fing_non')
fing_pred_train$class=stringr::str_replace_all(fing_pred_train$class,'1','inhibiotrs')
fing_pred_train$class=stringr::str_replace_all(fing_pred_train$class,'2','noninhibiotrs')
fing_pred_train$class=as.factor(fing_pred_train$class)


# Test data (predictions)
#base_test_predictions=readRDS('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/Multiple_Inputs/base_test_predictions.rds')
base_test_predictions=roc_test_base
# interaction fingerprints
inter_pred_test=base_test_predictions[[1]][[1]]
inter_pred_class_test=base_test_predictions[[1]][[2]]
inter_pred_test=cbind(inter_pred_class_test,inter_pred_test)
inter_pred_test=as.data.frame(inter_pred_test)
colnames(inter_pred_test)=c('class','inter_inh','inter_non')
inter_pred_test$class=stringr::str_replace_all(inter_pred_test$class,'1','inhibiotrs')
inter_pred_test$class=stringr::str_replace_all(inter_pred_test$class,'2','noninhibiotrs')
inter_pred_test$class=as.factor(inter_pred_test$class)
# descriptors
desc_pred_test=base_test_predictions[[2]][[1]]
desc_pred_class_test=base_test_predictions[[2]][[2]]
desc_pred_test=cbind(desc_pred_class_test,desc_pred_test)
desc_pred_test=as.data.frame(desc_pred_test)
colnames(desc_pred_test)=c('class','desc_inh','desc_non')
desc_pred_test$class=stringr::str_replace_all(desc_pred_test$class,'1','inhibiotrs')
desc_pred_test$class=stringr::str_replace_all(desc_pred_test$class,'2','noninhibiotrs')
desc_pred_test$class=as.factor(desc_pred_test$class)
# PubChem Fingerprints
fing_pred_test=base_test_predictions[[3]][[1]]
fing_pred_class_test=base_test_predictions[[3]][[2]]
fing_pred_test=cbind(fing_pred_class_test,fing_pred_test)
fing_pred_test=as.data.frame(fing_pred_test)
colnames(fing_pred_test)=c('class','fing_inh','fing_non')
fing_pred_test$class=stringr::str_replace_all(fing_pred_test$class,'1','inhibiotrs')
fing_pred_test$class=stringr::str_replace_all(fing_pred_test$class,'2','noninhibiotrs')
fing_pred_test$class=as.factor(fing_pred_test$class)

ensemble_train_1=cbind(inter_pred_train,desc_pred_train[,-1],fing_pred_train[,-1])
ensemble_train_2=cbind(inter_pred_train[c(1,3)],desc_non=desc_pred_train[,c(3)],fing_non=fing_pred_train[,3])
ensemble_train_3=cbind(inter_pred_train[c(1,2)],desc_non=desc_pred_train[,c(2)],fing_non=fing_pred_train[,2])

ensemble_test_1=cbind(inter_pred_test,desc_pred_test[,-1],fing_pred_test[,-1])
ensemble_test_2=cbind(inter_pred_test[c(1,3)],desc_non=desc_pred_test[,c(3)],fing_non=fing_pred_test[,3])
ensemble_test_3=cbind(inter_pred_test[c(1,2)],desc_non=desc_pred_test[,c(2)],fing_non=fing_pred_test[,2])

ensemble_dat_train=list(ensemble_train_1,ensemble_train_2,ensemble_train_3)
ensemble_dat_test=list(ensemble_test_1,ensemble_test_2,ensemble_test_3)

print('====== Training Stack Models =====')
for (dataset_i in c(1:length(ensemble_dat_train))) {
  # Train results table for stack models
  Results_Table_Ensemble_train = matrix(data = 0 , nrow = 13 , ncol = 7 ) 
  colnames(Results_Table_Ensemble_train) = c('Ensemble-RF','Ensemble-xgbLinear','Ensemble-xgbTree','Ensemble-treebag',
                                             'Ensemble-GBM','Ensemble-GLM','Ensemble-SVM')
  rownames(Results_Table_Ensemble_train)=c('Accuracy' , 'Kappa', 'Sens', 'Spec','Precision' , 'Recall','True Positive',
                                           'False Negative','False Positive','True Negative', 'F1','Matthews','AUC')
  
  # Test results table for stack models
  Results_Table_Ensemble_test = matrix(data = 0 , nrow = 13 , ncol = 7 ) 
  colnames(Results_Table_Ensemble_test) = c('Ensemble-RF','Ensemble-xgbLinear','Ensemble-xgbTree','Ensemble-treebag',
                                            'Ensemble-GBM','Ensemble-GLM','Ensemble-SVM')
  rownames(Results_Table_Ensemble_test)=c('Accuracy' , 'Kappa', 'Sens', 'Spec','Precision' , 'Recall','True Positive',
                                          'False Negative','False Positive','True Negative', 'F1','Matthews','AUC')
  
  algorithmList <- c( 'rf','xgbLinear','xgbTree','treebag','gbm','glm','svmRadial') 
  
  ensemble_models <- caretList(class~., data=ensemble_dat_train[[dataset_i]], trControl=mytrainControl, methodList=algorithmList)
  ensemble_results <- resamples(ensemble_models)
  print('====== Ensemble models Results ====')
  print(summary(ensemble_results))
  saveRDS(summary(ensemble_results),paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/Multiple_Inputs/RFE/ensemble_train_results_dataset_',dataset_i,'.rds'))
  
  Classifier_Ensemble= function(x){
    Results=confusionMatrix(x$pred$pred,x$pred$obs, mode = 'prec_recall') #truth table
  }
  
  ROC_Ensemble=function(x){
    probalities=cbind(x$pred$inhibiotrs,x$pred$noninhibiotrs)
    test_labels=x$pred$obs
    results=list(probalities,test_labels)
    return(results)
  }
  
  AUC_calc_Ensemble=function(x){
    auc_result=auc(x$pred$obs,x$pred$inhibiotrs)
  }
  
  # ======== Ensemble classifiers Train ========
  Classifiers_ensemble=list(
    Classifier_Ensemble(ensemble_models$rf),
    Classifier_Ensemble(ensemble_models$xgbLinear),
    Classifier_Ensemble(ensemble_models$xgbTree),
    Classifier_Ensemble(ensemble_models$treebag),
    Classifier_Ensemble(ensemble_models$gbm),
    Classifier_Ensemble(ensemble_models$glm),
    Classifier_Ensemble(ensemble_models$svmRadial)
  )
  roc_ensemble=list(
    ROC_Ensemble(ensemble_models$rf),
    ROC_Ensemble(ensemble_models$xgbLinear),
    ROC_Ensemble(ensemble_models$xgbTree),
    ROC_Ensemble(ensemble_models$treebag),
    ROC_Ensemble(ensemble_models$gbm),
    ROC_Ensemble(ensemble_models$glm),
    ROC_Ensemble(ensemble_models$svmRadial)
  )
  
  AUC_ensemble=list(
    AUC_calc_Ensemble(ensemble_models$rf),
    AUC_calc_Ensemble(ensemble_models$xgbLinear),
    AUC_calc_Ensemble(ensemble_models$xgbTree),
    AUC_calc_Ensemble(ensemble_models$treebag),
    AUC_calc_Ensemble(ensemble_models$gbm),
    AUC_calc_Ensemble(ensemble_models$glm),
    AUC_calc_Ensemble(ensemble_models$svmRadial)
  )
  
  # Results table for base models train
  for (i in c(1:7) ){
    Results_Table_Ensemble_train[1,i] = Classifiers_ensemble[[i]]$overall[1]*100   # accuracy
    Results_Table_Ensemble_train[2,i] = Classifiers_ensemble[[i]]$overall[2]*100      # kappa
    Results_Table_Ensemble_train[3,i] =  Classifiers_ensemble[[i]]$byClass[5]*100  # precision
    Results_Table_Ensemble_train[4,i] = Classifiers_ensemble[[i]]$byClass[6]*100  # recall  
    Results_Table_Ensemble_train[5,i] = Classifiers_ensemble[[i]]$byClass[1]*100  # sens
    Results_Table_Ensemble_train[6,i] = Classifiers_ensemble[[i]]$byClass[2]*100   #spec
    Results_Table_Ensemble_train[7,i] = Classifiers_ensemble[[i]]$table[1,1] # TrPp
    Results_Table_Ensemble_train[8,i] = Classifiers_ensemble[[i]]$table[1,2] # FN
    Results_Table_Ensemble_train[9,i] = Classifiers_ensemble[[i]]$table[2,1] # FP
    Results_Table_Ensemble_train[10,i] = Classifiers_ensemble[[i]]$table[2,2] # TN
    Results_Table_Ensemble_train[11,i] = Classifiers_ensemble[[i]]$byClass[7]*100   #F1
    Results_Table_Ensemble_train[12,i] = mcc(TP=Results_Table_Ensemble_train[7,i], FP= Results_Table_Ensemble_train[9,i], TN=Results_Table_Ensemble_train[10,i], FN= Results_Table_Ensemble_train[8,i]) # Matthews
    Results_Table_Ensemble_train[13,i] = AUC_ensemble[[i]]
  }
  
  print('Ensemble results in training')
  print(Results_Table_Ensemble_train)
  
  write.table(Results_Table_Ensemble_train,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/Multiple_Inputs/RFE/ensemble_train_results_dataset_',dataset_i,'.txt') )
  
  saveRDS(roc_ensemble,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/Multiple_Inputs/RFE/ensemble_train_predictions_dataset_',dataset_i,'.rds') )
  
  # --------- Test set Ensemble --------
  
  Test_Classifier_Ensemble= function(x){
    predictions <- predict.train(x, ensemble_dat_test[[dataset_i]]) # predict.train
    Results=confusionMatrix(predictions, ensemble_dat_test[[dataset_i]]$class, mode = 'prec_recall') #truth table
  }
  
  Test_ROC_Ensemble=function(x){
    probalities=predict.train(x, ensemble_dat_test[[dataset_i]],type = "prob")
    test_labels=ensemble_dat_test[[dataset_i]]$class
    results=list(probalities,test_labels)
    return(results)
  }
  
  Test_AUC_calc_Ensemble=function(x){
    predicted <- predict(x, ensemble_dat_test[[dataset_i]], type="prob")[,'inhibiotrs']
    auc_result=auc( ensemble_dat_test[[dataset_i]]$class,predicted)
  }
  
  # ======== base classifiers Test ========
  Classifiers_ensemble_test=list(
    Test_Classifier_Ensemble(ensemble_models$rf),
    Test_Classifier_Ensemble(ensemble_models$xgbLinear),
    Test_Classifier_Ensemble(ensemble_models$xgbTree),
    Test_Classifier_Ensemble(ensemble_models$treebag),
    Test_Classifier_Ensemble(ensemble_models$gbm),
    Test_Classifier_Ensemble(ensemble_models$glm),
    Test_Classifier_Ensemble(ensemble_models$svmRadial)
  )
  roc_ensemble_test=list(
    Test_ROC_Ensemble(ensemble_models$rf),
    Test_ROC_Ensemble(ensemble_models$xgbLinear),
    Test_ROC_Ensemble(ensemble_models$xgbTree),
    Test_ROC_Ensemble(ensemble_models$treebag),
    Test_ROC_Ensemble(ensemble_models$gbm),
    Test_ROC_Ensemble(ensemble_models$glm),
    Test_ROC_Ensemble(ensemble_models$svmRadial)
  )
  
  AUC_ensemble_test=list(
    Test_AUC_calc_Ensemble(ensemble_models$rf),
    Test_AUC_calc_Ensemble(ensemble_models$xgbLinear),
    Test_AUC_calc_Ensemble(ensemble_models$xgbTree),
    Test_AUC_calc_Ensemble(ensemble_models$treebag),
    Test_AUC_calc_Ensemble(ensemble_models$gbm),
    Test_AUC_calc_Ensemble(ensemble_models$glm),
    Test_AUC_calc_Ensemble(ensemble_models$svmRadial)
  )
  
  # Results table for base models test
  for (i in c(1:7) ){
    Results_Table_Ensemble_test[1,i] = Classifiers_ensemble_test[[i]]$overall[1]*100   # accuracy
    Results_Table_Ensemble_test[2,i] = Classifiers_ensemble_test[[i]]$overall[2]*100      # kappa
    Results_Table_Ensemble_test[3,i] =  Classifiers_ensemble_test[[i]]$byClass[5]*100  # precision
    Results_Table_Ensemble_test[4,i] = Classifiers_ensemble_test[[i]]$byClass[6]*100  # recall  
    Results_Table_Ensemble_test[5,i] = Classifiers_ensemble_test[[i]]$byClass[1]*100  # sens
    Results_Table_Ensemble_test[6,i] = Classifiers_ensemble_test[[i]]$byClass[2]*100   #spec
    Results_Table_Ensemble_test[7,i] = Classifiers_ensemble_test[[i]]$table[1,1] # TrPp
    Results_Table_Ensemble_test[8,i] = Classifiers_ensemble_test[[i]]$table[1,2] # FN
    Results_Table_Ensemble_test[9,i] = Classifiers_ensemble_test[[i]]$table[2,1] # FP
    Results_Table_Ensemble_test[10,i] = Classifiers_ensemble_test[[i]]$table[2,2] # TN
    Results_Table_Ensemble_test[11,i] = Classifiers_ensemble_test[[i]]$byClass[7]*100   #F1
    Results_Table_Ensemble_test[12,i] = mcc(TP=Results_Table_Ensemble_test[7,i], FP= Results_Table_Ensemble_test[9,i], TN=Results_Table_Ensemble_test[10,i], FN= Results_Table_Ensemble_test[8,i]) # Matthews
    Results_Table_Ensemble_test[13,i] = AUC_ensemble_test[[i]]
  }
  
  print('Base results in test')
  print(Results_Table_Ensemble_test)
  
  write.table(Results_Table_Ensemble_test,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/Multiple_Inputs/RFE/ensemble_test_results_dataset_',dataset_i,'.txt') )
  saveRDS(roc_ensemble_test,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/Multiple_Inputs/RFE/ensemble_test_predictions_dataset_',dataset_i,'.rds'))
  
  
  
  
  
} # close for loop of datsets








