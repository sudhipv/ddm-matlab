


function [Uc] =  GetGlobalCornerNode(npart,node_corner_part,node_remaining_part,node_corner,...
node_interior,Bc,Br,lambda)

d_c_global = 0;
Fcr_global = 0;
Dc = 0;

% Retrieving the global corner node solutions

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

G_r = b(n_r) - (A(n_r,n_i) * (A(n_i,n_i)\b(n_i)));

G_c = b(n_c) - (A(n_c,n_i) * (A(n_i,n_i)\b(n_i)));

d_clocal =  Bc(1:sc,:,i)' * (G_c - (s_cr * (s_rr\G_r)));

d_c_global = d_c_global + d_clocal;



l = Br(:,1:sr,i)' * lambda;

Fcr_global =  Fcr_global + Bc(1:sc,:,i)' * s_cr * (s_rr\l);


end

Dc = d_c_global + Fcr_global; % Global force vector for corner nodes
%%%%%%%%%%%%%%%%%%%

% Initial assumption
U_o = zeros(length(node_corner),1);
r_gamma_o = Dc;
z_c = DoPCGMLumpedTwoLevel(npart,U_o,r_gamma_o,node_corner_part,node_remaining_part,node_interior,Bc);

%%%%%%%%%%%%%%%%%%%

Uc = z_c;


end