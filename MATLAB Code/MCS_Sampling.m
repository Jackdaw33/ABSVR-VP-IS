function  x = MCS_Sampling(Probs, N )
% date： 2008-12-30
    Nx = Probs.Nx ;
    Para = Probs.Para ;
    for i = 1:Nx    
        ns = length(Para{i});% 变量的分布参数个数
        if ns==1,       x(:,i) = random(Probs.Dist{i}, Probs.Para{i}(1),[N,1]); 
        elseif  ns==2,  x(:,i) = random(Probs.Dist{i}, Probs.Para{i}(1),Probs.Para{i}(2),[N,1]); 
        elseif  ns==3,  x(:,i) = random(Probs.Dist{i}, Probs.Para{i}(3), Probs.Para{i}(2),Probs.Para{i}(1),[N,1]); % 针对gev 分布
        else            error('you must check the distribution!' ); 
        end
    end
end