function [Pf,CovPf,Ncall,REPE,Xi,Xtrain,Xtrain_int] = ABSVR_VPIS(Probis,Sinit,NcallFOSM,Nstop,stop,xis,alpha)
    % alpha - hyperparameter

    global Prob
    Nx = Prob.Nx;
    %SVR epsilon SVR model
    Hyperparameters1=[10^5  10^-5  1.*ones(1,Nx)];            %Initial values of Hyper-parameters
    lb1=[10  10^(-7)  10^-5.*ones(1,Nx)];                     %Lower bound of Hyper-parameters
    ub1=[10^10  0.01 10^5.*ones(1,Nx)];                       %Upper bound of Hyper-parameters
    XP = Prob.XP;
    %% initial samples 

    % add samples used in MPP solving
    Xtrain = Sinit(:,1:end-1);
    Ytrain = Sinit(:,end);
    N = length(xis);
    Ncall = NcallFOSM;
    Xtrain_int = Xtrain;
    Ytrain_int = Ytrain;
    %% Update the Epsilon-BSVR model using LS pool
    %initializing
    SVR1 = SVRmodel1(Xtrain,Ytrain,Hyperparameters1,lb1,ub1,'Gaussian'); % epsilon-insensitive loss
    Prob.SVR1 = SVR1;
    i = 0;
    while Ncall < Nstop
        i = i + 1;
        Xi = [];
        [fx,~]=SVRPredict1(xis,Prob.SVR1);
            if i == 1
                bar = Inf;
            else
                if isnan(REPE(i-1))
                    bar = Inf;
                else
                    bar = REPE(i-1);
                end
            end
            bar = 0.01+0.2*(1-exp(-bar));
            Nc = bar*N;
            Nc = round(Nc);
            gabs = sort(abs(fx));
            bar = gabs(Nc);

            Us_Idx = abs(fx) <= bar;
            Xi = xis(Us_Idx,:);
            [Nxtrain,~] = size(Xtrain);
            indtrained = [];
            for j = 1:Nxtrain
                indtrained = ismember(Xi,Xtrain(j,:),'rows');
                Xi(indtrained,:) = [];
            end
        [~,Xtrain,Ytrain,Ncall] = ABSVR_LearningFun(Xi,Probis,Xtrain,Ytrain,Ncall,'Ep-SVR',alpha);
        [Pf(i), CovPf] = PF_IS_Main(Prob,Probis,xis,Xtrain,Ytrain,'Ep-SVR');
        
        %% Umin and dpfmax
        [M,V]=SVRPredict1(xis,Prob.SVR1); 
        Sd = sqrt(V);

        for j = 1 : Prob.Nx
            fxi = pdf(Prob.Dist{j},xis(:,j), Prob.Para{j}(1),Prob.Para{j}(2));
            hxi = pdf(Probis.Dist{j},xis(:,j), Probis.Para{j}(1),Probis.Para{j}(2));
            fxhxi(:,j) = fxi./hxi;
        end
        fxhx = prod(fxhxi,2);
        pfail = normcdf(-abs(M./Sd));
        smax(i) = max(Sd);

        indsafe = pfail <= 0.05;
        pfail(indsafe) = 0;
        sumdpf(i) = sum(fxhx.*pfail);
        REPE(i) = sumdpf(i)/length(xis)/Pf(i);
        
        %% stopping criterion
        if  REPE(i) < stop
            break;
        end
    end  
end