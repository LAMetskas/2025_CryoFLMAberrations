function [subroi,centers]=pickbead(data,boxsize,N,type,centers)
start=floor(boxsize/2);
if isempty(centers)
    h=dipshow(data);
    diptruesize(h,400)
    centers = dipgetcoords(h,N);
end

switch type
    case 'single'
        subroi=zeros(2*start,2*start,N);
        for ii=1:N
            roi=data(centers(ii,2)-start+1:centers(ii,2)+start,centers(ii,1)-start+1:centers(ii,1)+start,centers(ii,3)+1);
            subroi(:,:,ii)=roi;
        end
    case 'stack'
        subroi=[];
        for ii=1:N
            roi=data(centers(ii,2)-start+1:centers(ii,2)+start,centers(ii,1)-start+1:centers(ii,1)+start,:);
            subroi=cat(3,subroi,roi);
        end
end

