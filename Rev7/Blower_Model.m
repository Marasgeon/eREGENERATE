classdef Blower_Model < handle
    % Blower_Model — Physics-based dynamic air blower model.
    %
    % Calculates the power required to push a massive volume of air through 
    % the structured adsorbent (monolith) during the Adsorption step of DAC.
    
    properties
        eta_isentropic % Isentropic efficiency [-]
        eta_mechanical % Mechanical/Motor efficiency [-]
        gamma          % Heat capacity ratio (Cp/Cv) for air [-]
    end
    
    methods
        function obj = Blower_Model()
            obj.eta_isentropic = 0.75; % Typical for industrial centrifugal fans
            obj.eta_mechanical = 0.90; % Typical motor efficiency
            obj.gamma          = 1.40; % For air (diatomic)
        end
        
        function W_blower = getPower(obj, Q_in_m3s, P_in_Pa, P_out_Pa)
            % getPower — Calculate the shaft power required for the blower.
            % 
            % INPUTS:
            %   Q_in_m3s : Inlet volumetric flow rate [m3/s]
            %   P_in_Pa  : Inlet pressure (usually atmospheric) [Pa]
            %   P_out_Pa : Outlet pressure (overcoming pressure drop) [Pa]
            %
            % OUTPUT:
            %   W_blower : Total electrical power drawn by the blower [W]
            
            if Q_in_m3s <= 0 || P_out_Pa <= P_in_Pa
                W_blower = 0;
                return;
            end
            
            % Isentropic compression power formula:
            % W_is = P_in * Q_in * (gamma / (gamma-1)) * [ (P_out/P_in)^((gamma-1)/gamma) - 1 ]
            term = (P_out_Pa / P_in_Pa)^((obj.gamma - 1) / obj.gamma) - 1;
            W_is = P_in_Pa * Q_in_m3s * (obj.gamma / (obj.gamma - 1)) * term;
            
            % Total electrical power
            W_blower = W_is / (obj.eta_isentropic * obj.eta_mechanical);
        end
    end
end
