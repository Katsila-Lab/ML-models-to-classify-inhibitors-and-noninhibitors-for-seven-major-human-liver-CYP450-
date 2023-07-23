library(caret)
library(mltools)
library(caretEnsemble)
library(pROC)


train_datasets=readRDS('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/train_datasets.rds')
#train_features=readRDS('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/train_features.rds')

train_features_ifps=readRDS("~/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/RFE_selection/ifps_RFE_results_all_combinations.rds")
train_features_ifps=train_features_ifps[[2]]
train_features_desc=readRDS("~/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/RFE_selection/desc_RFE_results_all_combinations.rds")
train_features_desc=train_features_desc[[2]]
train_features_fing=readRDS("~/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/RFE_selection/fing_RFE_results_all_combinations.rds")
train_features_fing=train_features_fing[[2]]

train_class=readRDS('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/train_class.rds')

print('load data')
# interactions fingerprints
ifps_train=train_datasets[[1]]
ifps_train2=cbind(train_class,ifps_train[,train_features_ifps])

# descriptors
desc_train=train_datasets[[2]]
desc_train2=cbind(train_class,desc_train[,train_features_desc])
# fingerprints
fing_train=train_datasets[[6]]
fing_train2=cbind(train_class,fing_train[,train_features_fing])

# ifps_res=readRDS('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/RFE_selection/ifps_RFE_results.rds')
# ifps_opt=ifps_res[[2]][1:16]

# desc_res=readRDS('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/RFE_selection/desc_RFE_results.rds')
# desc_opt=desc_res[[2]][1:16]

# fing_res=readRDS('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/RFE_selection/fing_RFE_results.rds')
# fing_opt=fing_res[[2]][1:16]


#train_dataset=cbind(train_class,ifps_train[,ifps_opt],desc_train[,desc_opt],fing_train[,fing_opt])
train_dataset=cbind(train_class,ifps_train[,train_features_ifps],desc_train[,train_features_desc],fing_train[,train_features_fing])
colnames(train_dataset)[1]='class'

test_datasets=readRDS('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/test_datasets_.rds')
test_class=readRDS('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/test_class.rds')

# interactions fingerprints
ifps_test=test_datasets[[1]]
# descriptors
desc_test=test_datasets[[2]]
# fingerprints
fing_test=test_datasets[[6]]

#test_dataset=cbind(test_class,ifps_test[,ifps_opt],desc_test[,desc_opt],fing_test[,fing_opt])
test_dataset=cbind(test_class,ifps_test[,train_features_ifps],desc_test[,train_features_desc],fing_test[,train_features_fing])
colnames(test_dataset)[1]='class'

print(paste0('preprocessing_dataset'))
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
# probabilities_mat_test_stack=data.frame()
# probabilities_mat_2_test_stack=list()
# testSet_labels_stack=factor()
# testSet_labels_2_stack=list()
# 
# Final_ROC_results_prob_test_stack=list()
# Final_ROC_results_labels_test_stack=list()

# ----- Create Table for Train Results ------
# table for base models

Results_Table_Base_train = matrix(data = 0 , nrow = 13 , ncol = 5 ) #'glmStepAIC','stepQDA','xgbDART','PRIM', 'adaboost','deepboost','xgbDART' 'SVM',
colnames(Results_Table_Base_train) = c('RF','xgbLinear','xgbTree',
                                       'treebag','gbm') 
rownames(Results_Table_Base_train)=c('Accuracy' , 'Kappa', 'Sens', 'Spec','Precision' , 'Recall','True Positive',
                                     'False Negative','False Positive','True Negative', 'F1','Matthews', 'AUC'  )

# ----- Create Table for Test Results ------
# table for base models

Results_Table_Base = matrix(data = 0 , nrow = 13 , ncol = 5 ) #'glmStepAIC','stepQDA','xgbDART','PRIM', 'adaboost','deepboost','xgbDART' 'SVM',
colnames(Results_Table_Base) = c('RF','xgbLinear','xgbTree',
                                 'treebag','gbm') 
rownames(Results_Table_Base)=c('Accuracy' , 'Kappa', 'Sens', 'Spec','Precision' , 'Recall','True Positive',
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
algorithmList <- c( 'rf','xgbLinear','xgbTree','treebag','gbm') #'svmRadial',
#algorithmList <- c( 'gbm')

seed=10
set.seed(seed)
base_models <- caretList(class~., data=Train_dataset, trControl=mytrainControl, methodList=algorithmList)
base_results <- resamples(base_models)
print('====== Base models Results ====')
print(summary(base_results))

#saveRDS(summary(base_results),paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/RFE_selection/base_train_results_dataset.rds'))
saveRDS(summary(base_results),paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/RFE_selection/base_train_results_dataset_02.rds'))

Classifier_Base_Train= function(x){
  Results=confusionMatrix(x$pred$pred,x$pred$obs, mode = 'prec_recall') #truth table
}

ROC_Base_Train=function(x){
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
  Classifier_Base_Train(base_models$rf),
  Classifier_Base_Train(base_models$xgbLinear),
  Classifier_Base_Train(base_models$xgbTree),
  Classifier_Base_Train(base_models$treebag),
  Classifier_Base_Train(base_models$gbm)
)
roc_test_base_train=list(
  ROC_Base_Train(base_models$rf),
  ROC_Base_Train(base_models$xgbLinear),
  ROC_Base_Train(base_models$xgbTree),
  ROC_Base_Train(base_models$treebag),
  ROC_Base_Train(base_models$gbm)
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

#write.table(Results_Table_Base_train,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/RFE_selection/base_train_results_dataset.txt') )
write.table(Results_Table_Base_train,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/RFE_selection/base_train_results_dataset_02.txt') )
#saveRDS(roc_test_base_train,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/RFE_selection/base_train_predictions_dataset.rds') )
saveRDS(roc_test_base_train,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/RFE_selection/base_train_predictions_dataset_02.rds') )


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

#write.table(Results_Table_Base,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/RFE_selection/base_test_results_dataset.txt') )
write.table(Results_Table_Base,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/RFE_selection/base_test_results_dataset_02.txt') )
#saveRDS(roc_test_base,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/RFE_selection/base_test_predictions_dataset.rds'))
saveRDS(roc_test_base,paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/RFE_selection/base_test_predictions_dataset_02.rds'))



