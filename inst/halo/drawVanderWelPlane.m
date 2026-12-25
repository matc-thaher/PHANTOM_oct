function drawVanderWelPlane(ax, options)
% DRAWVANDERWELPLANE  Shade the halo shape classification plane.
%
%   drawVanderWelPlane(ax) draws the plane on the axes AX using the
%   default grid resolution and disky radius.
%
%   drawVanderWelPlane(ax, 'n', N, 'diskyRadius', R) sets the grid
%   resolution N and the radius R of the disky region.
%
%   The plane follows the shape classification of van der Wel et al.
%   (2014). The horizontal axis is the intermediate-to-major axis ratio
%   (B/A) and the vertical axis is the minor-to-major axis ratio (C/A).
%   Only the triangle C/A <= B/A is physically allowed. The allowed
%   region is divided into three classes:
%       Disky      : within R of the corner (B/A, C/A) = (1, 0)
%       Elongated  : below the dividing line, outside the disky region
%       Spheroidal : above the dividing line, outside the disky region
%
%   Inputs
%       ax                 Target axes handle.
%       'n'                Grid points per axis (default 400).
%       'diskyRadius'      Radius of the disky region (default 0.4,
%                          valid range 0 < R < 0.7).
%
%   Example
%       figure; ax = axes;
%       drawVanderWelPlane(ax, 'n', 600, 'diskyRadius', 0.35);
%
%   Reference: van der Wel, A., et al. 2014, ApJ, 792, L6, "Geometry of
%   Star-Forming Galaxies from SDSS, 3D-HST, and CANDELS".
%   arXiv:1407.4233, doi:10.1088/2041-8205/792/1/L6
%
%   Mohammad Abu Thaher Chowdhury, December, 2026

    arguments
        ax (1,1) {mustBeA(ax,'matlab.graphics.axis.Axes')}
        options.n (1,1) double {mustBeInteger, mustBePositive} = 400
        options.diskyRadius (1,1) double {mustBePositive, mustBeLessThan(options.diskyRadius,0.7)} = 0.4
    end

    n = options.n;
    diskyRadius = options.diskyRadius;

    % Uniform grid over the unit square in (B/A, C/A)
    x = linspace(0,1,n);
    y = linspace(0,1,n);
    [Xg,Yg] = meshgrid(x,y);

    % Physically allowed region: C/A <= B/A
    allowed = Yg <= Xg;

    % Disky region: allowed points within diskyRadius of the corner (1,0)
    distToCorner = sqrt((Xg-1).^2 + Yg.^2);
    isDisky = allowed & (distToCorner <= diskyRadius);

    % Point on the disky arc at 45 degrees from the corner (1,0)
    arcMidX = 1 - diskyRadius*cosd(45);
    arcMidY = diskyRadius*sind(45);

    % Dividing line between elongated and spheroidal haloes. It passes
    % through the midpoint of the one-to-one line, p1, and the arc point, p2.
    p1 = [0.5, 0.5];
    p2 = [arcMidX, arcMidY];
    slope = (p2(2)-p1(2)) / (p2(1)-p1(1));
    intercept = p1(2) - slope*p1(1);
    lineY = slope*Xg + intercept;

    % Split the non-disky remainder into elongated (below the line)
    % and spheroidal (above the line)
    remainder = allowed & ~isDisky;
    isElongated = remainder & (Yg < lineY);
    isSpheroidal = remainder & (Yg >= lineY);

    % Region labels: 0 = disky, 1 = elongated, 2 = spheroidal, NaN = excluded
    region = nan(size(Xg));
    region(isDisky) = 0;
    region(isElongated) = 1;
    region(isSpheroidal) = 2;

    % Pastel colours for disky, elongated and spheroidal, in that order
    colorsRGB = [0.65 0.80 0.90; ...
                 0.98 0.62 0.62; ...
                 0.70 0.87 0.60];

    % Build the RGB image on a white background, one region at a time
    RGB = ones(n,n,3);
    for k = 1:3
        mask = (region == (k-1));
        for c = 1:3
            layer = RGB(:,:,c);
            layer(mask) = colorsRGB(k,c);
            RGB(:,:,c) = layer;
        end
    end

    % Draw the image; the forbidden region (C/A > B/A) is fully transparent
    im = image(ax,'XData',[0 1],'YData',[0 1],'CData',RGB, ...
        'AlphaData',0.4*double(allowed));
    set(ax,'YDir','normal');
    uistack(im,'bottom');   % keep the shading behind later plot objects
    hold(ax,'on');

    % One-to-one line (B/A = C/A), the upper edge of the allowed region
    plot(ax,[0 1],[0 1],'-','Color',[0.45 0.45 0.45], ...
        'LineWidth',1.2,'HandleVisibility','off');

    % Region labels. The disky label follows the radius so that it
    % stays inside the disky region.
    labelColor = [0.15 0.15 0.15];
    text(ax,1-0.5*diskyRadius*cosd(45),0.5*diskyRadius*sind(45),'Disky', ...
        'FontSize',11,'Color',labelColor,'HorizontalAlignment','center');
    text(ax,0.30,0.10,'Elongated', ...
        'FontSize',11,'Color',labelColor,'HorizontalAlignment','center');
    text(ax,0.55,0.65,'Spheroidal', ...
        'FontSize',11,'Color',labelColor,'HorizontalAlignment','center');
end