function root = setup_bmp()
%SETUP_BMP Add the project code to the current MATLAB session.
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root,'01_umulis2006'), ...
        fullfile(root,'01_umulis2006','functions'), ...
        fullfile(root,'02_dullard'));
end
