

function [Ur, Ui] =  GetGlobalRemainingNode(npart,node_corner_part,node_remaining_part,...
node_interior,Bc,Br,lambda,Uc)

% Retrieving the global remaining node solutions

for i=1:npart
     
n_c = unique(node_corner_part(any(node_corner_part(:,1,i),2),:,i));
n_r = unique(node_remaining_part(any(node_remaining_part(:,1,i),2),:,i));
n_i = unique(node_interior(any(node_interior(:,1,i),2),:,i));

sr = size(n_r,1);
sc = size(n_c,1);
si = size(n_i,1);

% Retrieving saved sub-domain matrices

Aname = sprintf('A_%d.mat',i);
bname = sprintf('b_%d.mat',i);
fileA = matfile(Aname);
fileb = matfile(bname);
A = fileA.A;
b = fileb.b;

s_rr = A(n_r,n_r) - (A(n_r,n_i) * inv(A(n_i,n_i)) * A(n_i,n_r));

F_i_local = b(n_i) - A(n_i,n_c)*Bc(1:sc,:,i)*Uc;

F_r_local = b(n_r) - (A(n_r,n_c)*Bc(1:sc,:,i)*Uc) - (Br(:,1:sr,i)' * lambda);

v1 = (F_r_local - (A(n_r,n_i)*inv(A(n_i,n_i)) * F_i_local));

Ur(1:sr,:,i) = inv(s_rr)*v1;

v2 = (F_i_local - (A(n_i,n_r)*Ur(1:sr,1,i)));

Ui(1:si,:,i) = inv(A(n_i,n_i))*v2;

end

end