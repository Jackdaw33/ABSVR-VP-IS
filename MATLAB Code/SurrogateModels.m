%% Select different model

function fun =  SurrogateModels(x,Mflag,Prob) 
    if strcmp(Mflag,'SVM')
            [~,~,fun] = svmpredict(rand(size(x,1),1),x,Prob.SVM);
        elseif strcmp(Mflag,'LS-SVR')
            [fun,~] = SVRPredict(x,Prob.SVR) ; 
        elseif strcmp(Mflag,'Ep-SVR')
            [fun,~] = SVRPredict1(x,Prob.SVR1);
        elseif strcmp(Mflag,'GPR')
            [fun,~,~] = predict(Prob.GPR,x);
        else
            warndlg('Undefined Model type!')
    end
end