import json
from check_algebra import control as algebra_control
from check_elliptic import control as elliptic_control

if __name__=='__main__':
    print(json.dumps(dict(algebra=algebra_control(),elliptic=elliptic_control()),indent=2,sort_keys=True))
