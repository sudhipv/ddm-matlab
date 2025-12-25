% Function for pre-conditioning


function [Z_o] = GetPreconditionedZ(numpartition,p_f,e_f,t_f,node_gamma,node_interior,r_gamma,R)


Z_o = zeros;

for i=1:numpartition
    
p = p_f(any(p_f(:,1,i),2),2:3,i)';
e = e_f(:,:,i)';
t = t_f(any(t_f(:,1:3,i),2),:,i)';

n_gamma = unique(node_gamma(any(node_gamma(:,1,i),2),:,i));
n_interior = unique(node_interior(any(node_interior(:,1,i),2),:,i));


Aname = sprintf('A_%d.mat',i);
fileA = matfile(Aname);
A = fileA.A;


Z_o = Z_o + R(1:size(n_gamma,1),:,i)'*A(n_gamma,n_gamma)*R(1:size(n_gamma,1),:,i)*r_gamma;

end


end
    
