function [Pf, CovPf] = PF_IS_Main(Probs,Probis,x,Xtrain,Ytrain,Mflag)

    methodinfo = 'Importance Sampling for Pf';
    if strcmp(Mflag,'LSF')
        Fung = Probs.Fungx;
    else
        Fung = @(x) SurrogateModels(x,Mflag,Probs);
    end

    Hmu = Probs.mu;
    Hsd = Probs.sd;
    Xpoint = x;
    N = length(x);
    for (j = 1:N) % 2022-06-24
        gx(j,:)  = Fung(Xpoint(j,:));
    end

    if strcmp(Mflag,'Ep-SVR')
        for i = 1:length(Ytrain)
            RowIdx = find(ismember(x,Xtrain(i,:),'rows'));
            gx(RowIdx,:) = Ytrain(i,:);
        end
    end
    Ifail = gx<0;
    Xfail = Xpoint(Ifail,:);
    [Nfail, ~]= size(Xfail);
    fxhxi = ones(Nfail,Probs.Nx);
    for i = 1 : Probs.Nx
        fxi = pdf(Probs.Dist{i},Xfail(:,i), Probs.Para{i}(1),Probs.Para{i}(2));
        hxi = pdf(Probis.Dist{i},Xfail(:,i), Probis.Para{i}(1),Probis.Para{i}(2));
        fxhxi(:,i) = fxi./hxi;
    end
    fxhx = prod(fxhxi,2);
    Pf    = 1/N *sum(fxhx); 
    VarPf = 1/(N-1)*(1/N*sum((fxhx).^2,'all')-Pf.^2);   % it is same with the following 2021-05-01
    CovPf = sqrt(VarPf)/Pf;
    


