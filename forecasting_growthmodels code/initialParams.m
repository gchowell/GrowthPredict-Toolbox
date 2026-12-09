
function params0=initialParams(data1,flag1)

switch flag1

    case -1
        params0=[1 1 1 sum(data1) data1(1) 1 1];
        
    case 0
        params0=[1 0.9 1 sum(data1) data1(1) 1 1];

    case 1
        params0=[0.1 0.9 1 sum(data1) data1(1) 1 1];

    case 2
        params0=[0.1 0.9 1 sum(data1) data1(1) 1 1];

    case 3
        params0=[0.1 1 1 sum(data1) data1(1) 1 1];

    case 4
        params0=[0.1 1 0.9 sum(data1) data1(1) 1 1];

    case 5

        %params0=[0.1 1 1 sum(data1) 1];

        % Keep the seed positive for the logarithm while preserving a zero observation.
        cSeed = data1(1);
        if cSeed == 0, cSeed = .01; end
        K_guess = sum(data1)-data1(1)+cSeed;
        r_guess = 1-cSeed/K_guess;
        if K_guess == cSeed
            a_guess = 1;  % limit of (1-C/K)/log(K/C)
        else
            a_guess = r_guess/log(K_guess/cSeed);
        end
        params0=[r_guess+0.001 1 a_guess sum(data1) data1(1) 1 1];

    otherwise
        params0=[0.1 0.9 1 sum(data1) data1(1) 1 1];

end

