function Prob = TDProb (NE)

   if NE == 5277 % 2 dimensional
        % Yu, Shui, et al. "Dynamic pruning-based Bayesian support vector regression for reliability analysis." 
        % Reliability Engineering & System Safety 244 (2024): 109922.

        Prob.Nx  = 2;   % number of random variables only x
        Prob.Dist = {'norm','norm'};  % distribution of x1/x2
        Prob.mu = [1.5  2.5];  % mean of x and z
        Prob.sd = [1    1];   % standard deviation of x and z 
        Prob.Fungx = @(x) sin(2.5*x(:,1))-(x(:,1).^2+4).*(x(:,2)-1)/20+5; % Performance function
        Prob = ParaStat(Prob,'StoP'); % Solve distriburion paras
   end

   if NE == 52777 % beam
        % Yu, Shui, et al. "Dynamic pruning-based Bayesian support vector regression for reliability analysis." 
        % Reliability Engineering & System Safety 244 (2024): 109922.

        Prob.Nx  = 9;   % number of random variables only x
        Prob.Dist = {'norm','norm','norm','norm','norm','ev','norm','unif','unif'};  % distribution of x1/x2
        Prob.Para = {[42,0.5],[5,0.1],[270,27],[3000,300],[3000,300],[27000,2700],[90000,9000],[59.75,60.25],[119.75,120.25]};
        seta1 = 10/180*pi;
        seta2 = 5/180*pi;
        M = @(x) x(:,4)*cos(seta1).*x(:,8)+x(:,5)*cos(seta2).*x(:,9);
        A = @(x) pi/4*(x(:,1).^2-(x(:,1)-2*x(:,2)).^2);
        I = @(x) pi/64*(x(:,1).^4-(x(:,1)-2*x(:,2)).^4); 
        s = @(x) (x(:,4)*sin(seta1)+x(:,5)*sin(seta2)+x(:,6))./A(x)+M(x).*x(:,1)/2./I(x);
        tao = @(x) x(:,7).*x(:,1)/4./I(x);
        Prob.Fungx = @(x) x(:,3)-sqrt(s(x).^2+3*tao(x).^2); % Performance function
        Prob = ParaStat(Prob,'PtoS'); % Solve distriburion paras
   end

   if NE == 7752 % A nonlinear oscillator
        % Song, Jingwen, et al. "Active learning line sampling for rare event analysis." 
        % Mechanical Systems and Signal Processing 147 (2021): 107113.

        Prob.Nx  = 6;   % number of random variables only x
        Prob.Dist = {'norm','norm','norm','norm','norm','norm'};  % distribution of x1/x2
        Prob.mu = [1 1 0.1 0.5 1 0.45];
        Prob.sd = [0.05 0.1 0.01 0.05 0.2 0.075];
        
        w = @(x) sqrt((x(:,2)+x(:,3))./x(:,1));
        Prob.Fungx = @(x) 3*x(:,4)-abs(2*x(:,6)./w(x).^2./x(:,1).*sin(w(x).*x(:,5)/2)); % Performance function
        Prob = ParaStat(Prob,'StoP'); % Solve distriburion paras
   end
