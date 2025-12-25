
% Function to compute Coarse grid residue

function z_0 = GetPreconditioner_FETIDP(npart,r_gamma_o,node_remaining_part,...
node_interior,Br,Dr)

r_gamma_global = 0;

for i=1:npart

n_r = unique(node_remaining_part(any(node_remaining_part(:,1,i),2),:,i));
n_i = unique(node_interior(any(node_interior(:,1,i),2),:,i));

sr = size(n_r,1);

% Retrieving saved sub-domain matrices

Aname = sprintf('A_%d.mat',i);
fileA = matfile(Aname);
A = fileA.A;

s_rr = A(n_r,n_r) - (A(n_r,n_i) * inv(A(n_i,n_i)) * A(n_i,n_r));

r_gamma_local = Br(:,1:sr,i) * Dr(1:sr,1:sr,i)* s_rr * Dr(1:sr,1:sr,i) * Br(:,1:sr,i)'* r_gamma_o;

r_gamma_global = r_gamma_global + r_gamma_local;

end

z_0 = r_gamma_global;

end