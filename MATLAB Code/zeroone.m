function x01 = zeroone(x)
    diff = max(x) - min(x);
    x01 = (x - min(x))./repmat(diff,length(x),1);
end