classdef SHSInstrument
    % 简单保存空间外差光谱仪参数。
    % 单位：波数 cm^-1，长度 cm，角度由调用处计算。

    properties 
        sigma1 = 6313
        sigma2 = 6378
        sigma_littrow = 6378
        width = 640
        height = 400
        d = 1 / (450 * 10)
        m = 1
        theta_littrow
        delta_x
        x
    end

    methods
        function obj = SHSInstrument()
            obj.theta_littrow = asind(obj.m / ...
                (2 * obj.d * obj.sigma_littrow));
            obj.delta_x = 1 / (8 * (obj.sigma2 - obj.sigma1) * ...
                tand(obj.theta_littrow));
            obj.x = ((1 - obj.width / 2):obj.width / 2) * obj.delta_x;
        end
    end
end
