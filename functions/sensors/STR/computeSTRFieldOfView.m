function fov = computeSTRFieldOfView(STR)
%==========================================================================
% computeSTRFieldOfView - Derive rectangular/diagonal optical FOV directly
%                         from detector geometry and focal length.
%==========================================================================
    halfWidthM=0.5*STR.resolution(1)*STR.pixelSize;
    halfHeightM=0.5*STR.resolution(2)*STR.pixelSize;
    fov.halfXDeg=atand(halfWidthM/STR.focalLength);
    fov.halfYDeg=atand(halfHeightM/STR.focalLength);
    fov.xDeg=2*fov.halfXDeg;
    fov.yDeg=2*fov.halfYDeg;
    fov.halfDiagonalDeg=atand(hypot(halfWidthM,halfHeightM)/STR.focalLength);
    fov.diagonalDeg=2*fov.halfDiagonalDeg;
end
