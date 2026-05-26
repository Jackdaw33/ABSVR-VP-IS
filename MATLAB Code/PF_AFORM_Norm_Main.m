function [XP,PfAFORM,beta,Ncall,Xinit2] = PF_AFORM_Norm_Main(Probk,flag,delta_beta)
% AFORM for Pf and design point 
% updated: 2021-04-10

    % clear
    % Probk =  OPTModel( NE );
    methodinfo = 'AFORM_Norm方法,PS';
    Nx = Probk.Nx; Dist = Probk.Dist ; 
    if strcmp(flag,'LSF')
        Fung = Probk.Fungx;
    else
        Fung = @(x) svm(x,Probk,flag);
    end
    
    global Ncall Xinit % number of calls of LSF, 2021
    Ncall = 0;
    Xinit = [];

    % 设定初值
    BetaInit = [3, 10];

    MU = Probk.mu;
    % if isfield(Probk, 'cov'),  SIGMA = Probk.cov.*Probk.mu; end
    if isfield(Probk, 'sd'), SIGMA =  Probk.sd; end
    for i=1:Nx
        if MU(i) == 0
           XP(i) = MU(i)+0.01;
        else
           XP(i) = MU(i);
        end
    end

    % XP = MU+1e-3
    beta = BetaInit(1);
    beta0 = BetaInit(2);
    options=optimset('Jacobian','off','MaxIter',1,'Tolfun',1e-4');
    flaginter = 0;
    %迭代求设计点，直到前后两次可靠性指标差值满足一定的要求
    while abs(beta-beta0)>=delta_beta && flaginter<50  % 1e-2
        beta0  = beta;
        Gradxi = Gradgx(XP,Probk,Fung);                                         %计算各变量偏导数在迭代出的点处的值
        lamda  = -(Gradxi.*SIGMA)./sqrt(sum((Gradxi.^2).*(SIGMA.^2)));         %计算lamda值
%        beta = fmincon(@(x) abs(FunBeta(x,lamda,Probk,Fung)),beta0,[],[],[],[],[],[],[],options);
        beta   = fsolve(@(x) FunBeta(x,lamda,Probk,Fung),beta0,options);
        XP     = MU+SIGMA.*lamda*beta;       %带入lamda后以可靠度指标beida表示的xi*的表达式
        flaginter = flaginter + 1;
    end
    
    %失效概率
    PfAFORM = normcdf(-beta);
%     gx = Fung(XP);
%     c0 = gx-sum(Gradxi.*XP);
%     mug = c0+sum(Gradxi.*MU);
%     sigmag=sum((Gradxi.*SIGMA).^2);
%     beta2=mug/sqrt(sigmag);
%     pf_mu=-Gradxi/sqrt(sigmag)*normpdf(beta2) ;                                      %灵敏度计算
%     pf_sigma=Gradxi.^2.*SIGMA*mug/sqrt(sigmag)^3*normpdf(beta2);


    Xinit2 = Xinit; % 过程点

    fprintf('\nAFOSM: Pf=%12.4e \t beta= %12.4e \n',PfAFORM,beta);
    
    
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function    outputing(fid,flaginter,Pf,beta,XP,gxp,pf_mu,pf_sigma)
    fprintf(fid,'\nNo. of iteration: %d',flaginter);
    if flaginter==1
        fprintf(fid,'\nThere may be something wrong with inter num is 1!');
    end
    fprintf(fid,'\nPf=%12.4e',Pf);
    fprintf(fid,'\nbeta= %12.4e',beta);
    fprintf(fid,'\ng(XP)= %12.4e',gxp);
    fprintf(fid,'\nXP = ');
    fprintf(fid,'%12.4e\t',XP);
    fprintf(fid,'\nSensitivity  of Mean and SD are\n');
    fprintf(fid,'%12.4e\t',pf_mu);
    fprintf(fid,'\n');
    fprintf(fid,'%12.4e\t',pf_sigma);
    fprintf(fid,'\n');

function gbeta = FunBeta(beta,cosx,Probk,Fungx)
% 关于beta 的方程，用于求解
    global Ncall Xinit

    MU =  Probk.mu; 
    % if isfield(Prob, 'cov'),  SIGMA = Prob.cov.*Prob.mu; end
    if isfield(Probk, 'sd'), SIGMA =  Probk.sd; end

    x = MU+beta.*cosx.*SIGMA;
    gbeta = Fungx(x) ;
     if (Xinit(end,end)-gbeta) > 0.01
        Xinit = [Xinit;x gbeta];
     end
    Ncall = Ncall +1;
    
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function Grad = Gradgx(XP,Probk,Fungx)     
% 计算指定点处的导数
% Date : 2009-4-30
% Date : 2022-09-19
    global Ncall Xinit
    % 求解导数
    NX = length(XP);
    Grad = zeros(size(XP));
    for i=1:NX
        if XP(i) == 0
            h = XP(i)+0.5;
        else
            h = XP(i)*0.01;
        end
        delta = zeros(size(XP));
        delta(i) = h;

        x = XP+delta/2;          g1 =  Fungx(x); Xinit = [Xinit;x g1];
        x = XP-delta/2;          g2 =  Fungx(x); Xinit = [Xinit;x g2];
        Grad(i) = (g1-g2)/h;
        
%         x = XP+delta;            g3 =  Probk.Fung(x);
%         x = XP-delta;            g4 =  Probk.Fung(x);
%         Grad(i) = 4.0/(3*h)*(g1-g2)-1.0/(6.0*h)*(g3-g4);
        
    end
    Ncall = Ncall + 2*NX;
         
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    function fun =  svm(x,Prob,Mflag)
        if strcmp(Mflag,'SVM')
                [~,~,fun] = svmpredict(rand(size(x,1),1),x,Prob.SVM);
            elseif strcmp(Mflag,'LS-SVR')
                [fun,~]=SVRPredict(x,Prob.SVR); 
            elseif strcmp(Mflag,'Ep-SVR')
                [fun,~]=SVRPredict1(x,Prob.SVR1);
            else
                warndlg('Undefined Model type!')
        end
