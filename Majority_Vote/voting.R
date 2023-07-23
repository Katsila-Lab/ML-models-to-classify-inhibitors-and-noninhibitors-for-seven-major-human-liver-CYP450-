


# for (dataset_i in c(1:23)) {
#   dataset_i=1
#   probabilities=readRDS(paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP1A2/Small/base_train_predictions_dataset_',dataset_i,'.rds') )
#   probabilities=readRDS(paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP1A2/Small/base_test_predictions_dataset_',dataset_i,'.rds') )
#   
#   Results_Table_Base_train=read.table(paste0('/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP1A2/Small/base_test_results_dataset_',dataset_i,'.txt') )
#   colnames(probabilities[[1]][[1]])=c('inhibiotrs','noninhibiotrs')
#   colnames(probabilities[[2]][[1]])=c('inhibiotrs','noninhibiotrs')
#   colnames(probabilities[[3]][[1]])=c('inhibiotrs','noninhibiotrs')
#   colnames(probabilities[[4]][[1]])=c('inhibiotrs','noninhibiotrs')
#   colnames(probabilities[[5]][[1]])=c('inhibiotrs','noninhibiotrs')
#   
#   results_mat=matrix(NA,ncol = 2)
#   results_mat=as.data.frame(results_mat)
#   colnames(results_mat)=c('class','probability')
#   
#   for (i in c(1:dim(probabilities[[1]][[1]])[1])) {
#     #i=414
#     # classifier 1
#     q1=which.max(probabilities[[1]][[1]][i,])
#     # classifier 2
#     q2=which.max(probabilities[[2]][[1]][i,])
#     # classifier 3
#     q3=which.max(probabilities[[3]][[1]][i,])
#     # classifier 4
#     q4=which.max(probabilities[[4]][[1]][i,])
#     # classifier 5
#     q5=which.max(probabilities[[5]][[1]][i,])
#     q_all=c(q1,q2,q3,q4,q5)
#     q=mclust::majorityVote(q_all)
#     major_class=colnames(probabilities[[1]][[1]])[as.numeric(q$majority)]
#     avg_prob=mean(c(probabilities[[1]][[1]][i,q$ind],probabilities[[2]][[1]][i,q$ind],probabilities[[3]][[1]][i,q$ind],probabilities[[4]][[1]][i,q$ind] ,probabilities[[5]][[1]][i,q$ind]))
#     results_mat[i,]=cbind(major_class,avg_prob)
#     #rownames(results_mat)[i]=rownames(all_database_pairs_embendings)[i]
#     
#   }
#   
# }
# 
# Results=caret::confusionMatrix(as.factor(results_mat$class),probabilities[[1]][[2]], mode = 'prec_recall') #truth table
# 
# my_mat=c()
# for (i in c(1:dim(probabilities[[1]][[1]])[1])) {
# 
#   # classifier 1
#   q1=which.max(probabilities[[1]][[1]][i,])
#   
#   major_class=colnames(probabilities[[1]][[1]])[q1]
#   #avg_prob=mean(c(probabilities[[1]][[1]][i,q$ind],probabilities[[2]][[1]][i,q$ind],probabilities[[3]][[1]][i,q$ind],probabilities[[4]][[1]][i,q$ind] ,probabilities[[5]][[1]][i,q$ind]))
#   my_mat[i]=major_class
#   #rownames(results_mat)[i]=rownames(all_database_pairs_embendings)[i]
#   
# }
# Results2=caret::confusionMatrix(as.factor(my_mat),probabilities[[1]][[2]], mode = 'prec_recall') #truth table
# 
# Results3=caret::confusionMatrix(sort(probabilities[[2]][[2]]),sort(probabilities[[1]][[2]]), mode = 'prec_recall') #truth table



majority_vote=function(input_path,output_path){
  Results_list=list()
  voting_list=list()
  for (dataset_i in c(1:23)) {
    #dataset_i=23
    probabilities=NA
    #input_path='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2C19/Final/base_test_predictions_dataset_'
    #input_path='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP1A2/Small/base_test_predictions_dataset_'
    
    my_path=input_path
    data_path=paste0(my_path,dataset_i,'.rds')
    try(probabilities<-readRDS(data_path),silent = T)
    
    if(is.na(probabilities)){
      next
    }else{
      probabilities[[1]]=cbind(as.data.frame(probabilities[[1]][[1]]),probabilities[[1]][[2]])
      colnames(probabilities[[1]])=c('inhibiotrs','noninhibiotrs','observation')
      probabilities[[1]]=probabilities[[1]][order(probabilities[[1]]$observation),]
      
      probabilities[[2]]=cbind(as.data.frame(probabilities[[2]][[1]]),probabilities[[2]][[2]])
      colnames(probabilities[[2]])=c('inhibiotrs','noninhibiotrs','observation')
      probabilities[[2]]=probabilities[[2]][order(probabilities[[2]]$observation),]
      
      probabilities[[3]]=cbind(as.data.frame(probabilities[[3]][[1]]),probabilities[[3]][[2]])
      colnames(probabilities[[3]])=c('inhibiotrs','noninhibiotrs','observation')
      probabilities[[3]]=probabilities[[3]][order(probabilities[[3]]$observation),]
      
      probabilities[[4]]=cbind(as.data.frame(probabilities[[4]][[1]]),probabilities[[4]][[2]])
      colnames(probabilities[[4]])=c('inhibiotrs','noninhibiotrs','observation')
      probabilities[[4]]=probabilities[[4]][order(probabilities[[4]]$observation),]
      
      probabilities[[5]]=cbind(as.data.frame(probabilities[[5]][[1]]),probabilities[[5]][[2]])
      colnames(probabilities[[5]])=c('inhibiotrs','noninhibiotrs','observation')
      probabilities[[5]]=probabilities[[5]][order(probabilities[[5]]$observation),]
      
      
      results_mat=matrix(NA,ncol = 2)
      results_mat=as.data.frame(results_mat)
      colnames(results_mat)=c('class','probability')
      
      for (i in c(1:dim(probabilities[[1]])[1] ))  {
        #i=523
        # classifier 1
        q1=which.max(probabilities[[1]][i,c(1:2)])
        # classifier 2
        q2=which.max(probabilities[[2]][i,c(1:2)])
        # classifier 3
        q3=which.max(probabilities[[3]][i,c(1:2)])
        # classifier 4
        q4=which.max(probabilities[[4]][i,c(1:2)])
        # classifier 5
        q5=which.max(probabilities[[5]][i,c(1:2)])
        q_all=c(q1,q2,q3,q4,q5)
        q=mclust::majorityVote(q_all)
        
        major_class=colnames(probabilities[[1]])[as.numeric(q$majority)]
        avg_prob=mean(c(probabilities[[1]][i,as.numeric(q$majority)],probabilities[[2]][i,as.numeric(q$majority)],probabilities[[3]][i,as.numeric(q$majority)],probabilities[[4]][i,as.numeric(q$majority)] ,probabilities[[5]][i,as.numeric(q$majority)]))
        
        
        # avg_prob_inh=mean(c(probabilities[[1]][i,1],probabilities[[2]][i,1],probabilities[[3]][i,1],probabilities[[4]][i,1] ,probabilities[[5]][i,1]))
        # avg_prob_non=mean(c(probabilities[[1]][i,2],probabilities[[2]][i,2],probabilities[[3]][i,2],probabilities[[4]][i,2] ,probabilities[[5]][i,2]))
        # 
        # 
        # 
        # if(as.numeric(q$majority)==1 & avg_prob_inh>avg_prob_non){  # inhibitors
        #   prevaled_class=colnames(probabilities[[1]])[1]
        #   avg_prob_inh=mean(c(probabilities[[1]][i,1],probabilities[[2]][i,1],probabilities[[3]][i,1],probabilities[[4]][i,1] ,probabilities[[5]][i,1]))
        # 
        # }else if(as.numeric(q$majority)==2 & avg_prob_inh<avg_prob_non){ # non-inhibitors  
        #   prevaled_class=colnames(probabilities[[1]])[2]
        #   avg_prob_non=mean(c(probabilities[[1]][i,2],probabilities[[2]][i,2],probabilities[[3]][i,2],probabilities[[4]][i,2] ,probabilities[[5]][i,2]))
        #   
        # }
        
        
        results_mat[i,]=cbind(major_class,avg_prob)
        #rownames(results_mat)[i]=rownames(all_database_pairs_embendings)[i]
        
      }
      
      my_mean=matrix(NA,ncol = 1,nrow = length(probabilities[[1]]$observation))
      my_mean=as.data.frame(my_mean)
      colnames(my_mean)='inhibiotrs'
      for (i1 in c(1:dim(my_mean)[1])) {
        my_mean[i1,]=mean(c(probabilities[[1]]$inhibiotrs[i1],probabilities[[2]]$inhibiotrs[i1],probabilities[[3]]$inhibiotrs[i1],
                            probabilities[[4]]$inhibiotrs[i1],probabilities[[5]]$inhibiotrs[i1]))
      }
      
      Results_Table_Base_train = matrix(data = 0 , nrow = 13 , ncol = 1 ) #'glmStepAIC','stepQDA','xgbDART','PRIM', 'adaboost','deepboost','xgbDART' 'SVM',
      colnames(Results_Table_Base_train) = paste0('dataset_',dataset_i)
      rownames(Results_Table_Base_train)=c('Accuracy' , 'Kappa', 'Sens', 'Spec','Precision' , 'Recall','True Positive',
                                           'False Negative','False Positive','True Negative', 'F1','Matthews', 'AUC'  )
      
      
      Results=caret::confusionMatrix(as.factor(results_mat$class),probabilities[[1]]$observation, mode = 'prec_recall') #truth table
      auc_result=pROC::auc(probabilities[[1]]$observation,my_mean$inhibiotrs)
      
      i=1
      Results_Table_Base_train[1,i] = Results$overall[1]*100   # accuracy
      Results_Table_Base_train[2,i] = Results$overall[2]*100      # kappa
      Results_Table_Base_train[3,i] =  Results$byClass[5]*100  # precision
      Results_Table_Base_train[4,i] = Results$byClass[6]*100  # recall  
      Results_Table_Base_train[5,i] = Results$byClass[1]*100  # sens
      Results_Table_Base_train[6,i] = Results$byClass[2]*100   #spec
      Results_Table_Base_train[7,i] =Results$table[1,1] # TrPp
      Results_Table_Base_train[8,i] =Results$table[1,2] # FN
      Results_Table_Base_train[9,i] =Results$table[2,1] # FP
      Results_Table_Base_train[10,i] =Results$table[2,2] # TN
      Results_Table_Base_train[11,i] = Results$byClass[7]*100   #F1
      Results_Table_Base_train[12,i] = mltools::mcc(TP=Results_Table_Base_train[7,i], FP= Results_Table_Base_train[9,i], TN=Results_Table_Base_train[10,i], FN= Results_Table_Base_train[8,i]) # Matthews
      Results_Table_Base_train[13,i] = auc_result[[1]]
      
      
      
      voting_list[dataset_i]=list(results_mat)
      names(voting_list)[dataset_i]=paste0('dataset_',dataset_i)
      
      Results_list[dataset_i]=list(Results_Table_Base_train)
      names(Results_list)[dataset_i]=paste0('dataset_',dataset_i)
    } # closing if
    
    
  } # closing dataset for
  
  saveRDS(voting_list,paste0(output_path,'voting_list.rds'))
  saveRDS(Results_list,paste0(output_path,'results_list.rds'))
} # close function

print('CYP1A2')
# CYP1A2 training
input_CYP1A2_train='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP1A2/Small/base_train_predictions_dataset_'
output_CYP1A2_train='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/Majority_Vote/Results/CYP1A2/train_'
majority_vote(input_CYP1A2_train,output_CYP1A2_train)
# CYP1A2 test
input_CYP1A2_test='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP1A2/Small/base_test_predictions_dataset_'
output_CYP1A2_test='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/Majority_Vote/Results/CYP1A2/test_'
majority_vote(input_CYP1A2_test,output_CYP1A2_test)

print('CYP2A6')
# CYP2A6 training
input_CYP2A6_train='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2A6/Small/base_train_predictions_dataset_'
output_CYP2A6_train='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/Majority_Vote/Results/CYP2A6/train_'
majority_vote(input_CYP2A6_train,output_CYP2A6_train)
# CYP2A6 test
input_CYP2A6_test='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2A6/Small/base_test_predictions_dataset_'
output_CYP2A6_test='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/Majority_Vote/Results/CYP2A6/test_'
majority_vote(input_CYP2A6_test,output_CYP2A6_test)

print('CYP2B6')
# CYP2B6 training
input_CYP2B6_train='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2B6/Small/base_train_predictions_dataset_'
output_CYP2B6_train='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/Majority_Vote/Results/CYP2B6/train_'
majority_vote(input_CYP2B6_train,output_CYP2B6_train)
# CYP2B6 test
input_CYP2B6_test='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2B6/Small/base_test_predictions_dataset_'
output_CYP2B6_test='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/Majority_Vote/Results/CYP2B6/test_'
majority_vote(input_CYP2B6_test,output_CYP2B6_test)

print('CYP2D6')
# CYP2D6 training
input_CYP2D6_train='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2D6/Small/base_train_predictions_dataset_'
output_CYP2D6_train='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/Majority_Vote/Results/CYP2D6/train_'
majority_vote(input_CYP2D6_train,output_CYP2D6_train)
# CYP2D6 test
input_CYP2D6_test='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2D6/Small/base_test_predictions_dataset_'
output_CYP2D6_test='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/Majority_Vote/Results/CYP2D6/test_'
majority_vote(input_CYP2D6_test,output_CYP2D6_test)

print('CYP2C9')
# CYP2C9 training
input_CYP2C9_train='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2C9/Final/base_train_predictions_dataset_'
output_CYP2C9_train='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/Majority_Vote/Results/CYP2C9/train_'
majority_vote(input_CYP2C9_train,output_CYP2C9_train)
# CYP2C9 test
input_CYP2C9_test='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2C9/Final/base_test_predictions_dataset_'
output_CYP2C9_test='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/Majority_Vote/Results/CYP2C9/test_'
majority_vote(input_CYP2C9_test,output_CYP2C9_test)

print('CYP2C19')
# CYP2C19 training
input_CYP2C19_train='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2C19/Final/base_train_predictions_dataset_'
output_CYP2C19_train='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/Majority_Vote/Results/CYP2C19/train_'
majority_vote(input_CYP2C19_train,output_CYP2C19_train)
# CYP2C19 test
input_CYP2C19_test='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP2C19/Final/base_test_predictions_dataset_'
output_CYP2C19_test='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/Majority_Vote/Results/CYP2C19/test_'
majority_vote(input_CYP2C19_test,output_CYP2C19_test)

print('CYP3A4')
# CYP3A4 training
input_CYP3A4_train='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/Final/base_train_predictions_dataset_'
output_CYP3A4_train='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/Majority_Vote/Results/CYP3A4/train_'
majority_vote(input_CYP3A4_train,output_CYP3A4_train)
# CYP3A4 test
input_CYP3A4_test='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/Final/base_test_predictions_dataset_'
output_CYP3A4_test='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/Majority_Vote/Results/CYP3A4/test_'
majority_vote(input_CYP3A4_test,output_CYP3A4_test)


