function [up,east,north] = vp_userframe(lat, lon)
    up = [cosd(lat).*cosd(lon), cosd(lat).*sind(lon), sind(lat)];
    east = [-sind(lon), cosd(lon), zeros(size(lon))];
    north = [-sind(lat).*cosd(lon), -sind(lat).*sind(lon), cosd(lat)];
end
