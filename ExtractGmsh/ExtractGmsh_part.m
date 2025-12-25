%Extract gmsh with partition

file = fullfile('squarepart4new.msh_000001');

% 4th line gives number of nodes in the mesh

nodenumber = dlmread(file,' ',[4 0, 4 0]);
nodes = dlmread(file,' ',[5 0 nodenumber+4 3]);
% 3 Lines after node number are descriptions
% 3rd line after nodes provides number of elements

elenumber = dlmread(file,' ',[nodenumber+7 0, nodenumber+7 0]);
maxtagnum = max(dlmread(file,' ',[nodenumber+8 2 elenumber+nodenumber+7 2]));
elements = dlmread(file,' ',[nodenumber+8 0 elenumber+nodenumber+7 maxtagnum+5]);

% Here line elements will have last digit assigned 0 by code which is not
% required

points = nodes(1:nodenumber,2:3); % <x-co-ordinate, y co-ordinate>

% Loop to find the position of starting of triangles from element array
for i=1:elenumber
    
    if(elements(i,2) == 2)
        tristart = i;
        break
    end
end


% Handling Partitioned MSH file

% tag number for all edges will be same, they belong to only 

edges = elements(1:tristart-1,5:9); % <geometrical tag ,number of part, partID, node 1, node 2 > 

triangles = elements(tristart:elenumber, 6:maxtagnum+6); % <partnumber, partID, node1, node 2, node3>

% 6th tag is number of partitions the element is shared with

% 3rd tag is the number of tags, First two tags are physical and
% geometrical identities

numpartition = max(elements(tristart:elenumber,7)) 

% Finding out the size of triangle and assigning it to zero to avaoid using
% Dynamic Memory Allocation

% Triangles, edges, points are the matrices with all the triangles,edges and points in domain
%where as triangle,edge and point are 3D matrices with seperated out
%quantities in terms of patitions

for j = 1:numpartition
    n = 0;
    ns = 0;
   
for i=1:size(triangles,1)
    
  if(triangles(i,2) == j)
      n = n +1;
  end
  
%   if(j==1 && triangles(i,1) ~= 1)
%      ns = ns+1;
%   end
  
  
end
num(j) = n;
triangle = zeros(num(j),3,j);

% if(j==1)
%  node_shared = zeros(ns*3);
%  node_indep = zeros(size(triangles,1)-ns*3);
% end

end

% Seperated out the triangles with respect to partition number in a 3D
% matrix with 3rd indice corresponding to partition it belongs traingle(:,:,1) - 1st partition 

% traingle(:,:,1) < node1, node2, node3> in partition 1
% traingle(:,:,2) < node1, node2, node3> in partition 2 and so on

for j=1:numpartition
    n = 0;
    ns = 0;
    ni = 0;
for i=1:size(triangles,1)
    
    partnumtri = triangles(i,1);
    
  if(triangles(i,2) == j)
      n = n +1;
      triangle(n,:,j) = triangles(i,partnumtri+2:partnumtri+4);
  end
  
%   if(j==1)
%        if(triangles(i,1) == 1)
%            ns = ns+1;
%            node_indep(ns:ns+2) = triangles(i,partnumtri+2:partnumtri+4);
%        end
%       
%       
%       
%   end
    
  
end
end

% Seperating out the edges

for j= 1:numpartition
    n = 0;
    
for i = 1:size(edges,1)
    
    if(edges(i,3) == j)
      n = n +1;
      edge(n,1,j) = edges(i,1);
      edge(n,2:3,j) = edges(i,4:5);
    end
    
end
     
end

% edge(:,:,1) = <physical edge number, node 1, node 2> partition 1
% edge(:,:,2) = <physical edge number, node 1, node 2> partition 2


% Seperating out the points

for j=1:numpartition
    n = 0;
    k = 0;
for i=1:size(triangles,1)
    
    partnumtri = triangles(i,1);
    
  if(triangles(i,2) == j)
      n = n +1;
      point(1,n+k:n+2+k,j) = triangles(i,partnumtri+2:partnumtri+4);
      k = k+2;
  end
end
end

% point contains just node numbers in each partition. Since the shared
% nodes are not seperated out it contains repetitive node numbers.
points = unique(points); % REmoving the repeated nodes
%Save Mesh data
dlmwrite('points.txt', points,' ')
dlmwrite('edges.txt', edges,' ')
dlmwrite('triangles.txt', triangles,' ')

%Save Mesh data

for j = 1:numpartition
    fname1 = sprintf('point_%d.txt', j);
    fname2 = sprintf('edge_%d.txt', j);
    fname3 = sprintf('triangle_%d.txt', j);
    dlmwrite(fname1, point(:,:,j)',' ')
    dlmwrite(fname2, edge(:,:,j),' ')
    dlmwrite(fname3, triangle(:,:,j),' ')
end








