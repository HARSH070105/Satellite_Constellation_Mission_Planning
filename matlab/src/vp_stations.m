function S = vp_stations()
% VP_STATIONS  Major satellite tracking / TT&C / GNSS-monitoring station sites (public locations, approximate).
%   S.name, S.lat [deg], S.lon [deg]; the first entry is the study ground station (Bengaluru / ISTRAC).
    T = { 'Bengaluru (ISTRAC)',13.03,77.57; 'Svalbard (SvalSat)',78.23,15.40; 'Troll (Antarctica)',-72.01,2.53; 'Kiruna (Esrange)',67.86,20.96; ...
          'Fairbanks (ASF)',64.86,-147.85; 'Kourou (CSG)',5.25,-52.80; 'Hawaii (South Point)',19.01,-155.66; 'Perth (Dongara)',-29.05,115.35; ...
          'Santiago (Chile)',-33.15,-70.67; 'Hartebeesthoek',-25.89,27.69; 'Wallops (NASA)',37.94,-75.46; 'Guam',13.57,144.86; 'Maspalomas',27.76,-15.63; 'Jiamusi (China)',46.80,130.33 };
    S.name = T(:,1); S.lat = cell2mat(T(:,2)); S.lon = cell2mat(T(:,3));
end
