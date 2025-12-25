% Function for matrix vector product


function [Q] = GetMatrixVectorProduct(numpartition,p_f,e_f,t_f,node_gamma,node_interior,R,P)


Q_global = zeros;

for i=1:numpartition
    
p = p_f(any(p_f(:,1,i),2),2:3,i)';
e = e_f(:,:,i)';
t = t_f(any(t_f(:,1:3,i),2),:,i)';

n_gamma = unique(node_gamma(any(node_gamma(:,1,i),2),:,i));
n_interior = unique(node_interior(any(node_interior(:,1,i),2),:,i));


Aname = sprintf('A_%d.mat',i);
fileA = matfile(Aname);
A = fileA.A;

p_s = R(1:size(n_gamma,1),:,i)*P;
u1 = A(n_interior,n_gamma) * p_s;
u2 = A(n_interior,n_interior)\u1;
u3 = A(n_gamma,n_interior)*u2;
u4 = A(n_gamma,n_gamma)*p_s;
Q_local = u4 - u3;
Q_global = Q_global + R(1:size(n_gamma,1),:,i)'*Q_local;

end

Q = Q_global;
end
    
