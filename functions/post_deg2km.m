function km = post_deg2km(deg)
%POST_DEG2KM Arc length (km) of an angle on a sphere of radius 6371 km.
%   Same result and class as deg2km(deg) of the Mapping Toolbox, without
%   requiring it. Note: applied to grid cells in geographic coordinates
%   this ignores the cos(latitude) shortening of east-west distances.
km = 6371 .* ((pi / 180) .* deg);
end
