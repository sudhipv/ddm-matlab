
% Function to get residue


function [r_gamma_o] = GetResidue_FETIDP(npart,node_corner_part,node_remaining_part,node_corner,...
node_interior,Bc,Br)

d_c_global = 0;
z_r_global = 0;

for i=1:npart

n_c = unique(node_corner_part(any(node_corner_part(:,1,i),2),:,i));
n_r = unique(node_remaining_part(any(node_remaining_part(:,1,i),2),:,i));
n_i = unique(node_interior(any(node_interior(:,1,i),2),:,i));

sr = size(n_r,1);
sc = size(n_c,1);
% Retrieving saved sub-domain matrices

Aname = sprintf('A_%d.mat',i);
bname = sprintf('b_%d.mat',i);
fileA = matfile(Aname);
fileb = matfile(bname);
A = fileA.A;
b = fileb.b;

s_rr = A(n_r,n_r) - (A(n_r,n_i) * inv(A(n_i,n_i)) * A(n_i,n_r));

s_cr = A(n_c,n_r) - (A(n_c,n_i) * inv(A(n_i,n_i)) * A(n_i,n_r));

s_rc = A(n_r,n_c) - (A(n_r,n_i) * inv(A(n_i,n_i)) * A(n_i,n_c));

s_cc = A(n_c,n_c) - (A(n_c,n_i) * inv(A(n_i,n_i)) * A(n_i,n_c));

G_r = b(n_r) - (A(n_r,n_i) * inv(A(n_i,n_i)) * b(n_i));

G_c = b(n_c) - (A(n_c,n_i) * inv(A(n_i,n_i)) * b(n_i));

d_c_local =  Bc(1:sc,:,i)' * (G_c - (s_cr * inv(s_rr)*G_r));

d_c_global = d_c_global + d_c_local;

end

%%%%%%%%%%%%%%%%%%%

% Initial assumption
U_o = zeros(length(node_corner),1);
r_gamma_o = d_c_global;
z_c = DoPCGMLumpedTwoLevel(npart,U_o,r_gamma_o,node_corner_part,node_remaining_part,node_interior,Bc);

%%%%%%%%%%%%%%%%%%%

for i=1:npart
     
n_c = unique(node_corner_part(any(node_corner_part(:,1,i),2),:,i));
n_r = unique(node_remaining_part(any(node_remaining_part(:,1,i),2),:,i));
n_i = unique(node_interior(any(node_interior(:,1,i),2),:,i));

sr = size(n_r,1);
sc = size(n_c,1);

% Retrieving saved sub-domain matrices

Aname = sprintf('A_%d.mat',i);
bname = sprintf('b_%d.mat',i);
fileA = matfile(Aname);
fileb = matfile(bname);
A = fileA.A;
b = fileb.b;

s_rr = A(n_r,n_r) - (A(n_r,n_i) * inv(A(n_i,n_i)) * A(n_i,n_r));

s_rc = A(n_r,n_c) - (A(n_r,n_i) * inv(A(n_i,n_i)) * A(n_i,n_c));

G_r = b(n_r) - (A(n_r,n_i) * inv(A(n_i,n_i)) * b(n_i));

z_c_local = Bc(1:sc,:,i) * z_c;

v2 = s_rr\(s_rc * z_c_local);

v3 = Br(:,1:sr,i) * v2;

v4 = s_rr\G_r;

v5 = Br(:,1:sr,i) * v4;

z_r_local = v5 - v3;

z_r_global = z_r_global + z_r_local;

end
r_gamma_o = z_r_global;
end
