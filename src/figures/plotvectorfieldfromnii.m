function plotvectorfieldfromnii(plane,nii_orig,warptomni,ptpth)


repfactor = 17;      % reduce number of vecors by factor
logscale = 0.3;     % nonlinearly scales vector magnitudes. logscale < 1 --> extreme ef-values exponentially get smaller
linscale = 0.7;       % scales vector magnitudes linearly
color = [1 0 0];

% nii_field: 4-dimensional nii specifiying X, Y and Z components of efield
% nii_fibers: fiberdata (specified how?)

if warptomni
    % save 4d nii temporarily as 3d nii
    load('transformoptions_template')
    imgtmp = [];
    for d = 1:3
        niitmp = nii_orig;
        niitmp.img = nii_orig.img(:,:,:,d);
        niitmp.fname = [ptpth,filesep,'tmp.nii'];
        ea_write_nii(niitmp)
        [options.root,options.patientname]=fileparts(fileparts(niitmp.fname));
        options.root= [options.root,filesep];
        from = niitmp.fname;
        to = [ptpth,filesep,'gltmp.nii'];
        ea_ants_apply_transforms(options,from,to,0,'','',4);
        nii_field = ea_load_nii(to);
        imgtmp = cat(4,imgtmp,nii_field.img);
    end
    nii_field.img = imgtmp;
else
    nii_field = nii_orig;
end

% Plot quiver field
data = nii_field.img;
mat = nii_field.mat;
dim = nii_field.dim;
spacing = sum(mat(1:3,1:3));
range = [mat*[1,1,1,1]',mat*[dim,1]'];
range(end,:) = [];


% Find vxindex with maximum ef-value
efmagn = vecnorm(data,2,4);
[maxef,maxind] = max(efmagn(:));
[maxssub(1),maxssub(2),maxssub(3)] = ind2sub(size(efmagn),maxind);


if ~isnan(plane)
    

    planeind = maxssub(plane);
    
    position = mat*[planeind,planeind,planeind,1]';
    position = position(plane);
    
    % Plane: 1 =x, 2 = y, 3 = z;
    disp(['Open Lead-DBS Scene and load backdrop of choice. Highest EF position at plane number ',...
        num2str(plane),' is at ', num2str(position),'mm'] )
    keyboard
    im = gca;
    
        % Set settings for efield visulaization. Plane defines the plane on which
    % the ef vectors will be projected.
    setdefaultsetting_efield(im,plane);
    
    % Reduce data to plane
    
    switch plane
        case 1
            [QuiverCoordx,QuiverCoordy,QuiverCoordz] = meshgrid(position,range(2,1):spacing(2):range(2,end),range(3,1):spacing(3):range(3,end));
            QuiverData = squeeze(data(planeind,1:repfactor:end,1:repfactor:end,:));
        case 2
            [QuiverCoordx,QuiverCoordy,QuiverCoordz] = meshgrid(range(1,1):spacing(1):range(1,end),position,range(3,1):spacing(3):range(3,end));
            QuiverData = squeeze(data(1:repfactor:end,planeind,1:repfactor:end,:));
        case 3
            [QuiverCoordx,QuiverCoordy,QuiverCoordz] = meshgrid(range(1,1):spacing(1):range(1,end),range(2,1):spacing(2):range(2,end),position);
            QuiverData = squeeze(data(1:repfactor:end,1:repfactor:end,planeind,:));
    end
    
    keyboard
    % Reduce vector density
    QuiverCoordx = squeeze(QuiverCoordx(1,1:repfactor:end,1:repfactor:end));
    QuiverCoordy = squeeze(QuiverCoordy(1,1:repfactor:end,1:repfactor:end));
    QuiverCoordz = squeeze(QuiverCoordz(1,1:repfactor:end,1:repfactor:end));
    
    % Rescale Arrow length
    qneg = double(QuiverData>0)*2-1;
    QuiverData = abs(QuiverData).^logscale.*qneg;
    QuiverData = QuiverData*linscale;
    
    % Invert arrows
    QuiverData = -QuiverData;
    
    QuiverData = reshape(QuiverData,[],3);
    
    hold on
    quiver3D([QuiverCoordx(:),QuiverCoordy(:),QuiverCoordz(:)], [QuiverData(:,1),zeros(size(QuiverData(:,1))),QuiverData(:,3)],color,'arrowRadius', 0.05);
    
else

    % For some reason the dimensions need to be shuffled here
    [QuiverCoordy,QuiverCoordx,QuiverCoordz] = meshgrid(range(2,1):spacing(2):range(2,end),range(1,1):spacing(1):range(1,end),range(3,1):spacing(3):range(3,end));
    
    % Scale stuff
    qneg = double(data>0)*2-1;
    data_scaled = abs(data).^logscale.*qneg;
    data_scaled = data_scaled*linscale;
    data_scaled = -data_scaled;
    
    
    % Crop field to sphere with maxr radius around peak value
    maxr = 10;
    
    maxcoord = mat*[maxssub,1]';
    maxcoord(end) = [];
    allcoords = [QuiverCoordx(:),QuiverCoordy(:),QuiverCoordz(:)];
    alldists = vecnorm(allcoords-maxcoord',2,2);
    oob = alldists>maxr;
    repreduce = true(size(oob));
    repreduce(1:repfactor:length(oob)) = false;
    expoints = repreduce|oob;
    
    QuiverCoordx(expoints) = [];
    QuiverCoordy(expoints) = [];
    QuiverCoordz(expoints) = [];
    
    QuiverVector_x = data_scaled(:,:,:,1);
    QuiverVector_x(expoints) = [];
    QuiverVector_y = data_scaled(:,:,:,2);
    QuiverVector_y(expoints) = [];
    QuiverVector_z = data_scaled(:,:,:,3);
    QuiverVector_z(expoints) = [];
        
        keyboard
    im = gca;
    
    hold on
    quiver3D([QuiverCoordx;QuiverCoordy;QuiverCoordz]', [QuiverVector_x;QuiverVector_y;QuiverVector_z]',color,'arrowRadius', 0.05);

    
end