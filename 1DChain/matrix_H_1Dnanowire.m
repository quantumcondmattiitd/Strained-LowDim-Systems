% work in Nambu basis [ci_u ci_d c*i_d -c*i_u]

function H = matrix_H_1Dnanowire(N,t,t0,alpha,mu,Delta,h)
H=zeros(4*N,4*N);
mu =  mu - 2*t0;

for ii=1:N
    
    k=(ii-1)*4 + 1;
    
    H(k,k) = -mu(ii)+h;
    H(k+1,k+1) = -mu(ii)-h;
    H(k+2,k+2) = mu(ii) + h;
    H(k+3,k+3) = mu(ii)-h;
    
    H(k,k+2) = Delta;
    H(k+1,k+3) = Delta;
    H(k+2,k) = Delta;
    H(k+3,k+1) = Delta;
    
    if ii<N
        
        H(k,k+4) = -t(ii);
        H(k,k+5) = alpha(ii);
        H(k+1,k+4) = -alpha(ii);
        H(k+1,k+5) = -t(ii);
        
        H(k+2,k+6) = t(ii);
        H(k+2,k+7) = -alpha(ii);
        H(k+3,k+6) = alpha(ii);
        H(k+3,k+7) = t(ii);
        
        H(k+4,k) = -t(ii);
        H(k+5,k) = alpha(ii);
        H(k+4,k+1) = -alpha(ii);
        H(k+5,k+1) = -t(ii);
        
        H(k+6,k+2) = t(ii);
        H(k+7,k+2) = -alpha(ii);
        H(k+6,k+3) = alpha(ii);
        H(k+7,k+3) = t(ii);
        
        
    end
    
end
end