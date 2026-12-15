import pulumi
import pulumi_aws as aws

def build(prefix: str, tags: dict):
    vpc = aws.ec2.Vpc(f"{prefix}-vpc",
        cidr_block="10.0.0.0/16", enable_dns_support=True, enable_dns_hostnames=True,
        tags={**tags, "Name": f"{prefix}-vpc"})
    igw = aws.ec2.InternetGateway(f"{prefix}-igw", vpc_id=vpc.id, tags=tags)
    rt = aws.ec2.RouteTable(f"{prefix}-rt", vpc_id=vpc.id,
        routes=[aws.ec2.RouteTableRouteArgs(cidr_block="0.0.0.0/0", gateway_id=igw.id)], tags=tags)
    # opt-in-not-required excludes Local Zones (us-east-1-nyc/mia/phl) and Wavelength zones — those
    # don't support EFS mount targets or Batch. Leaves the standard AZs (us-east-1a..1f, ordered).
    azs = aws.get_availability_zones(state="available",
        filters=[{"name": "opt-in-status", "values": ["opt-in-not-required"]}])
    def subnet(i, cidr, **zone):
        sn = aws.ec2.Subnet(f"{prefix}-subnet-{i}", vpc_id=vpc.id, cidr_block=cidr,
            map_public_ip_on_launch=True, tags={**tags, "Name": f"{prefix}-subnet-{i}"}, **zone)
        aws.ec2.RouteTableAssociation(f"{prefix}-rta-{i}", subnet_id=sn.id, route_table_id=rt.id)
        return sn.id
    subnet_ids = [subnet(i, cidr, availability_zone=azs.names[i])
                  for i, cidr in enumerate(["10.0.1.0/24", "10.0.2.0/24"])]
    # Extra AZs for the NVMe compute environments only. Pinned to a few instance types, their spot
    # capacity varies by AZ: on 2026-09-25 a six-type 256 GiB NVMe set had a placement score of 9/10
    # for 30 instances in use1-az2, but only 2-3 in the first two AZs. The 'optimal' and markers
    # compute environments stay on the first two: a subnet change is a Batch infrastructure update,
    # which replaces instances under running jobs.
    # Zone IDs, because us-east-1's zone names map to different zones in each account; use1-az3 is
    # left out because it offers none of the NVMe types.
    all_subnet_ids = subnet_ids + [subnet(i, cidr, availability_zone_id=zone_id)
        for i, (zone_id, cidr) in enumerate(
            [("use1-az1", "10.0.3.0/24"), ("use1-az2", "10.0.4.0/24"), ("use1-az5", "10.0.5.0/24")],
            start=len(subnet_ids))]
    instance_sg = aws.ec2.SecurityGroup(f"{prefix}-instance-sg", vpc_id=vpc.id,
        description="varaccam batch instances",
        egress=[aws.ec2.SecurityGroupEgressArgs(protocol="-1", from_port=0, to_port=0,
            cidr_blocks=["0.0.0.0/0"])], tags=tags)
    efs_sg = aws.ec2.SecurityGroup(f"{prefix}-efs-sg", vpc_id=vpc.id,
        description="varaccam EFS (NFS 2049 from batch instances)",
        ingress=[aws.ec2.SecurityGroupIngressArgs(protocol="tcp", from_port=2049, to_port=2049,
            security_groups=[instance_sg.id])],
        egress=[aws.ec2.SecurityGroupEgressArgs(protocol="-1", from_port=0, to_port=0,
            cidr_blocks=["0.0.0.0/0"])], tags=tags)
    return {"vpc": vpc, "subnet_ids": subnet_ids, "all_subnet_ids": all_subnet_ids,
            "instance_sg_id": instance_sg.id, "efs_sg_id": efs_sg.id}
