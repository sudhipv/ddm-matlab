% Function for matrix vector product


function [Q] = GetMatrixVectorProductFETIDP(npart,node_corner_part,node_remaining_part,node_corner,...
node_interior,Bc,Br,P)

Q_global = 0;
V2 = 0;

for i=1:npart

n_c = unique(node_corner_part(any(node_corner_part(:,1,i),2),:,i));
n_r = unique(node_remaining_part(any(node_remaining_part(:,1,i),2),:,i));
n_i = unique(node_interior(any(node_interior(:,1,i),2),:,i));

sr = size(n_r,1);
sc = size(n_c,1);
% Retrieving saved sub-domain matrices

Aname = sprintf('A_%d.mat',i);
fileA = matfile(Aname);
A = fileA.A;

s_rr = A(n_r,n_r) - (A(n_r,n_i) * inv(A(n_i,n_i)) * A(n_i,n_r));

s_rc = A(n_r,n_c) - (A(n_r,n_i) * inv(A(n_i,n_i)) * A(n_i,n_c));

s_cr = A(n_c,n_r) - (A(n_c,n_i) * inv(A(n_i,n_i)) * A(n_i,n_r));

s_cc = A(n_c,n_c) - (A(n_c,n_i) * inv(A(n_i,n_i)) * A(n_i,n_c));

Ps = Br(:,1:sr,i)' * P;

v1 = s_rr\Ps;

v2 = s_cr * v1;

V2 =  V2 + Bc(1:sc,:,i)' * v2;

end

%%%%%%%%%%%%%%%%%%%

% Initial assumption
U_o = zeros(length(node_corner),1);
r_gamma_o = V2;
V3 = DoPCGMLumpedTwoLevel(npart,U_o,r_gamma_o,node_corner_part,node_remaining_part,node_interior,Bc);

%%%%%%%%%%%%%%%%%%%

for i=1:npart
     
n_c = unique(node_corner_part(any(node_corner_part(:,1,i),2),:,i));
n_r = unique(node_remaining_part(any(node_remaining_part(:,1,i),2),:,i));
n_i = unique(node_interior(any(node_interior(:,1,i),2),:,i));

sr = size(n_r,1);
sc = size(n_c,1);

% Retrieving saved sub-domain matrices

Aname = sprintf('A_%d.mat',i);
fileA = matfile(Aname);
A = fileA.A;

Ps = Br(:,1:sr,i)' * P;

s_rr = A(n_r,n_r) - (A(n_r,n_i) * inv(A(n_i,n_i)) * A(n_i,n_r));

s_rc = A(n_r,n_c) - (A(n_r,n_i) * inv(A(n_i,n_i)) * A(n_i,n_c));

v3 = Bc(1:sc,:,i) * V3;

v4 = (s_rc * v3);

v5 = v4 + Ps;

Qs = s_rr\v5;

Q_global = Q_global + Br(:,1:sr,i) * Qs;

end

Q = Q_global;

end
    
